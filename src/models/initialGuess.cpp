#include "balloon/models/initialGuess.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
#include <optional>
#include <queue>
#include <sstream>

#include "balloon/models/dynamicsBalloon.hpp"

namespace OB {

namespace {

constexpr double kInfD = std::numeric_limits<double>::infinity();

// Piece of an altitude schedule: altitude linear in time from h0 to h1 over dur.
struct Segment { double dur, h0, h1; };

struct Candidate {
    std::vector<Segment> seg;
    double T = 0, E = 0;
    std::string label;
};

struct Ctx {
    const BalloonModel& b;
    const WindProfile&  wind;
    const GuessRequest& rq;
};

Vec3 W(const Ctx& c, double h) { return c.wind.consultateWindAtAltitude(h); }

// Wind at a position (3-D features included).
Vec3 Wxy(const Ctx& c, double x, double y, double h) { return c.wind.at(x, y, h); }

// ∫ W dt over a transit from ha to hb at |v| = v (Simpson, 16 panels).
void transitDrift(const Ctx& c, double ha, double hb, double v, double& dx, double& dy, double& dur) {
    dx = dy = 0.0;
    const double dh = std::abs(hb - ha);
    dur = dh / v;
    if (dh < 1e-6) return;
    const int M = 16;
    for (int i = 0; i <= M; ++i) {
        const double w = (i == 0 || i == M) ? 1.0 : (i % 2 ? 4.0 : 2.0);
        const Vec3 wi = W(c, ha + (hb - ha) * i / M);
        dx += w * wi.x;
        dy += w * wi.y;
    }
    dx *= dur / (3.0 * M);
    dy *= dur / (3.0 * M);
}

// Position-aware transit from (x, y): Heun steps that follow the drift through the 3-D field.
// Without features the wind depends on h only and this is the Simpson rule above (same results as before).
void transitDriftXY(const Ctx& c, double x, double y, double ha, double hb, double v,
                    double& dx, double& dy, double& dur) {
    if (!c.wind.hasFeatures()) { transitDrift(c, ha, hb, v, dx, dy, dur); return; }
    dur = std::abs(hb - ha) / v;
    dx = dy = 0.0;
    if (dur < 1e-9) return;
    const int M = 16;
    const double dt = dur / M;
    double px = x, py = y;
    for (int i = 0; i < M; ++i) {
        const double h0 = ha + (hb - ha) * i / M, h1 = ha + (hb - ha) * (i + 1) / M;
        const Vec3 w0 = Wxy(c, px, py, h0);
        const Vec3 w1 = Wxy(c, px + w0.x * dt, py + w0.y * dt, h1);
        px += 0.5 * (w0.x + w1.x) * dt;
        py += 0.5 * (w0.y + w1.y) * dt;
    }
    dx = px - x;
    dy = py - y;
}

double energyOf(const BalloonModel& b, double T, double climb_m, double v) {
    // E ≈ (P_av + c1·ε)·T + Σ_transits (c1·v + c2·v²)·|Δh|/v = (P_av + c1·ε)·T + (c1 + c2·v)·Σ|Δh|
    // (c1·ε: floor of the C∞ |v_z| ≈ √(v_z²+ε²), paid even when hovering in a layer)
    return (b.p_avionics_kw + b.c1_pump_kj_per_m * b.eps_vz_mps) * T
         + (b.c1_pump_kj_per_m + b.c2_pump_kj_s_per_m2 * v) * climb_m;
}

// Altitude schedule h0 → ha (cruise ta) → hb (cruise tb) → hf. hb < 0 → single layer.
// Returns false when no non-negative cruise times reach B.
bool buildCandidate(const Ctx& c, double ha, double hb, double v, Candidate& out) {
    const auto& rq = c.rq;
    std::vector<double> stops{rq.h0, ha};
    if (hb >= 0.0) stops.push_back(hb);
    const double h_end = rq.hf.value_or(stops.back());

    // Drift of the transits (h0→ha, ha→hb, hb→hf).
    double Dx = rq.xf - rq.x0, Dy = rq.yf - rq.y0, climb = 0.0, t_tr = 0.0;
    std::vector<double> tr_dur;
    std::vector<double> path = stops;
    path.push_back(h_end);
    for (size_t i = 0; i + 1 < path.size(); ++i) {
        double dx, dy, dur;
        transitDrift(c, path[i], path[i + 1], v, dx, dy, dur);
        Dx -= dx; Dy -= dy;
        climb += std::abs(path[i + 1] - path[i]);
        t_tr += dur;
        tr_dur.push_back(dur);
    }

    double ta = 0.0, tb = 0.0;
    const Vec3 Wa = W(c, ha);
    if (hb < 0.0) {
        const double w2 = Wa.x * Wa.x + Wa.y * Wa.y;
        if (w2 < 1e-4) return false;
        ta = (Dx * Wa.x + Dy * Wa.y) / w2;
        const double ex = Dx - ta * Wa.x, ey = Dy - ta * Wa.y;
        if (ta < 0.0 || std::hypot(ex, ey) > 0.02 * std::max(1.0, std::hypot(Dx, Dy))) return false;
    } else {
        const Vec3 Wb = W(c, hb);
        const double det = Wa.x * Wb.y - Wa.y * Wb.x;
        if (std::abs(det) < 1e-3) return false;
        ta = (Dx * Wb.y - Dy * Wb.x) / det;
        tb = (Wa.x * Dy - Wa.y * Dx) / det;
        if (ta < 0.0 || tb < 0.0) return false;
    }

    out.seg.clear();
    out.seg.push_back({tr_dur[0], rq.h0, ha});
    out.seg.push_back({ta, ha, ha});
    if (hb >= 0.0) {
        out.seg.push_back({tr_dur[1], ha, hb});
        out.seg.push_back({tb, hb, hb});
    }
    out.seg.push_back({tr_dur.back(), stops.back(), h_end});
    out.seg.erase(std::remove_if(out.seg.begin(), out.seg.end(), [](const Segment& s) { return s.dur < 1e-9; }),
                  out.seg.end());
    out.T = t_tr + ta + tb;
    out.E = energyOf(c.b, out.T, climb, v);
    if (!(out.T > 1.0)) return false;

    std::ostringstream o;
    o.precision(0);
    o << std::fixed << "layer_mix: " << ha << " m for " << ta << " s";
    if (hb >= 0.0) o << " -> " << hb << " m for " << tb << " s";
    o << " (est. T=" << out.T << " s, E=" << out.E << " kJ, climb rate " << std::setprecision(2) << v << " m/s)";
    out.label = o.str();
    return true;
}

// Altitude and vertical speed (NED) of the schedule at time t.
void scheduleAt(const std::vector<Segment>& seg, double t, double& h, double& vz) {
    double t0 = 0.0;
    for (const auto& s : seg) {
        if (t <= t0 + s.dur || &s == &seg.back()) {
            const double tau = s.dur > 0 ? std::clamp((t - t0) / s.dur, 0.0, 1.0) : 1.0;
            h  = s.h0 + tau * (s.h1 - s.h0);
            vz = s.dur > 0 ? -(s.h1 - s.h0) / s.dur : 0.0;
            return;
        }
        t0 += s.dur;
    }
    h = seg.empty() ? 0.0 : seg.back().h1;
    vz = 0.0;
}

// Integrate the schedule through the wind and sample N nodes.
InitialGuess sampleSchedule(const Ctx& c, const std::vector<Segment>& seg, double T) {
    const auto& rq = c.rq;
    const int N = rq.N, sub = std::max(1, rq.cfg.substeps_per_node);
    InitialGuess g;
    g.tf = T;
    g.t.resize(N); g.x.resize(N); g.y.resize(N); g.z.resize(N); g.E.resize(N); g.vz.resize(N);
    double x = rq.x0, y = rq.y0, E = rq.E0;
    const double dt = T / ((N - 1) * sub);
    for (int k = 0; k < N; ++k) {
        const double tk = T * k / (N - 1);
        double h, vz;
        scheduleAt(seg, tk, h, vz);
        g.t[k] = tk; g.x[k] = x; g.y[k] = y; g.z[k] = -h; g.E[k] = E; g.vz[k] = vz;
        if (k == N - 1) break;
        for (int s = 0; s < sub; ++s) {
            double hm, vzm;
            scheduleAt(seg, tk + (s + 0.5) * dt, hm, vzm);
            Vec3 w = Wxy(c, x, y, hm);
            if (c.wind.hasFeatures()) w = Wxy(c, x + 0.5 * w.x * dt, y + 0.5 * w.y * dt, hm);   // midpoint (RK2)
            x += w.x * dt;
            y += w.y * dt;
            E += balloonPower_t(vzm, c.b) * dt;
        }
    }
    // Distribute the residual drift linearly in time so the guess ends at B.
    const double ex = rq.xf - g.x.back(), ey = rq.yf - g.y.back();
    for (int k = 0; k < N; ++k) {
        g.x[k] += ex * g.t[k] / T;
        g.y[k] += ey * g.t[k] / T;
    }
    return g;
}

// Minimum over nodes of the hard-NFZ inside measure max_f sd_f (> buffer ⇔ clear).
bool clearOfNfz(const GuessRequest& rq, const InitialGuess& g) {
    if (!rq.nfz || !rq.nfz_defs) return true;
    const auto& hss = rq.nfz->getHalfSpaces();
    for (size_t j = 0; j < hss.size(); ++j) {
        if ((*rq.nfz_defs)[j].strictness < 1.0) continue;
        for (size_t k = 0; k < g.x.size(); ++k) {
            double m = -kInfD;
            for (const auto& h : hss[j]) m = std::max(m, h.nx * g.x[k] + h.ny * g.y[k] + h.nz * g.z[k] - h.d);
            if (m < rq.nfz_buffer_m) return false;
        }
    }
    return true;
}

InitialGuess linearGuess(const Ctx& c, const std::string& why) {
    const auto& rq = c.rq;
    const double Dx = rq.xf - rq.x0, Dy = rq.yf - rq.y0, D = std::max(1.0, std::hypot(Dx, Dy));
    // Best along-track wind speed in the envelope sets a plausible duration.
    double best = 0.0;
    for (double h = c.b.alt_min_m; h <= c.b.alt_max_m; h += 100.0) {
        const Vec3 w = W(c, h);
        best = std::max(best, (w.x * Dx + w.y * Dy) / D);
    }
    const double T = D / std::max(1.0, 0.5 * best);
    const double hf = rq.hf.value_or(rq.h0);
    std::vector<Segment> seg{{T, rq.h0, hf}};
    InitialGuess g = sampleSchedule(c, seg, T);
    for (int k = 0; k < rq.N; ++k) {   // straight line A → B (the classic cold start)
        const double s = g.t[k] / T;
        g.x[k] = rq.x0 + s * Dx;
        g.y[k] = rq.y0 + s * Dy;
    }
    g.T_ref = g.T_utopia = T;
    g.E_ref = g.E_utopia = std::max(1.0, g.E.back() - rq.E0);
    g.description = "linear: straight line A->B at constant altitude (" + why + ")";
    return g;
}


// ── Graph search (Dijkstra) over (position cell, altitude level) ────────────────
// A balloon moves only through the wind of its current altitude, so the "motion
// primitives" are: hold the altitude for τ seconds (drift = W(h)·τ) or move one level
// up / down at the cruise climb rate (drift = ∫W dt along the transit). The cost is the
// α-blend of time and energy used by the layer search, so it is consistent with it.
// Moves that enter a hard NFZ (plus a margin that absorbs the cell size) are discarded.
// This is the balloon counterpart of the base optimiser's Hybrid A*: it finds MULTI-layer
// routes (staircases through a maze of NFZ) that the 2-layer search cannot represent.
struct GNode {
    double x, y, t, E, cost;
    int level, parent;
    Segment seg;
};

bool graphSchedule(const Ctx& c, const std::vector<double>& H, double v, double alpha, double T_rng, double E_rng,
                   std::vector<Segment>& out, double& cell_out, int& expanded,
                   double* T_route = nullptr, double* E_route = nullptr) {
    const auto& rq = c.rq;
    const double D = std::hypot(rq.xf - rq.x0, rq.yf - rq.y0);
    const double cell = std::max(300.0, D / 45.0);
    cell_out = cell;
    const double pad = (c.wind.hasFeatures() ? 1.0 : 0.6) * D + 5.0 * cell;   // gyres need room to swing out
    const double xmin = std::min(rq.x0, rq.xf) - pad, ymin = std::min(rq.y0, rq.yf) - pad;
    const double xmax = std::max(rq.x0, rq.xf) + pad, ymax = std::max(rq.y0, rq.yf) + pad;
    const int nx = static_cast<int>(std::ceil((xmax - xmin) / cell)) + 1;
    const int ny = static_cast<int>(std::ceil((ymax - ymin) / cell)) + 1;

    // Altitude levels: 500 m grid of H plus the start (and fixed final) altitude.
    std::vector<double> L;
    for (double h : H) {
        const double q = h / 500.0;
        if (std::abs(q - std::round(q)) < 1e-9) L.push_back(h);
    }
    L.push_back(rq.h0);
    if (rq.hf) L.push_back(*rq.hf);
    std::sort(L.begin(), L.end());
    L.erase(std::unique(L.begin(), L.end(), [](double a, double b) { return std::abs(a - b) < 1.0; }), L.end());
    const int nl = static_cast<int>(L.size());
    auto levelOf = [&](double h) {
        int best = 0;
        for (int i = 1; i < nl; ++i) if (std::abs(L[i] - h) < std::abs(L[best] - h)) best = i;
        return best;
    };
    const int l0 = levelOf(rq.h0);
    const int lf = rq.hf ? levelOf(*rq.hf) : -1;

    const double buf = rq.nfz_buffer_m + 0.35 * cell;
    auto clear = [&](double x, double y, double h) {
        if (!rq.nfz || !rq.nfz_defs) return true;
        const auto& hss = rq.nfz->getHalfSpaces();
        for (size_t j = 0; j < hss.size(); ++j) {
            if ((*rq.nfz_defs)[j].strictness < 1.0) continue;
            double m = -kInfD;
            for (const auto& q : hss[j]) m = std::max(m, q.nx * x + q.ny * y + q.nz * (-h) - q.d);
            if (m < buf) return false;
        }
        return true;
    };
    auto key = [&](double x, double y, int l) {
        const int ix = static_cast<int>((x - xmin) / cell), iy = static_cast<int>((y - ymin) / cell);
        if (ix < 0 || iy < 0 || ix >= nx || iy >= ny) return -1L;
        return (static_cast<long>(ix) * ny + iy) * nl + l;
    };
    const double e_hold = c.b.p_avionics_kw + c.b.c1_pump_kj_per_m * c.b.eps_vz_mps;
    auto cost = [&](double T, double E) { return (1.0 - alpha) * T / T_rng + alpha * E / E_rng; };

    std::vector<GNode> nodes;
    std::vector<double> best(static_cast<size_t>(nx) * ny * nl, kInfD);
    using QE = std::pair<double, int>;
    std::priority_queue<QE, std::vector<QE>, std::greater<QE>> pq;
    nodes.push_back({rq.x0, rq.y0, 0.0, 0.0, 0.0, l0, -1, {0, 0, 0}});
    best[key(rq.x0, rq.y0, l0)] = 0.0;
    pq.push({0.0, 0});
    const long goal_ix = static_cast<long>((rq.xf - xmin) / cell), goal_iy = static_cast<long>((rq.yf - ymin) / cell);

    int goal = -1;
    expanded = 0;
    while (!pq.empty() && expanded < 1500000) {
        const auto [cst, id] = pq.top();
        pq.pop();
        const GNode n = nodes[id];
        const long k = key(n.x, n.y, n.level);
        if (cst > best[k] + 1e-12) continue;
        ++expanded;
        const long ix = static_cast<long>((n.x - xmin) / cell), iy = static_cast<long>((n.y - ymin) / cell);
        if (ix == goal_ix && iy == goal_iy && (lf < 0 || n.level == lf)) { goal = id; break; }

        auto push = [&](double dx, double dy, double dur, double dE, int level, const Segment& sg) {
            const double nxp = n.x + dx, nyp = n.y + dy;
            const long kk = key(nxp, nyp, level);
            if (kk < 0) return;
            for (int i = 1; i <= 4; ++i) {   // sample the move for NFZ clearance
                const double f = i / 4.0;
                if (!clear(n.x + f * dx, n.y + f * dy, sg.h0 + f * (sg.h1 - sg.h0))) return;
            }
            const double t = n.t + dur, E = n.E + dE, cc = cost(t, E);
            if (cc >= best[kk]) return;
            best[kk] = cc;
            nodes.push_back({nxp, nyp, t, E, cc, level, id, sg});
            pq.push({cc, static_cast<int>(nodes.size()) - 1});
        };
        // hold the level (3-D wind: Heun step through the field, the wind depends on the position)
        {
            const Vec3 w = Wxy(c, n.x, n.y, L[n.level]);
            const double tau = std::clamp(cell / std::max(std::hypot(w.x, w.y), 1e-3), 120.0, 1500.0);
            Vec3 wm = w;
            if (c.wind.hasFeatures()) {
                const Vec3 w1 = Wxy(c, n.x + w.x * tau, n.y + w.y * tau, L[n.level]);
                wm = Vec3{0.5 * (w.x + w1.x), 0.5 * (w.y + w1.y), 0.0};
            }
            push(wm.x * tau, wm.y * tau, tau, e_hold * tau, n.level, {tau, L[n.level], L[n.level]});
        }
        // one level up / down
        for (int dl : {-1, 1}) {
            const int l2 = n.level + dl;
            if (l2 < 0 || l2 >= nl) continue;
            double dx, dy, dur;
            transitDriftXY(c, n.x, n.y, L[n.level], L[l2], v, dx, dy, dur);
            const double dh = std::abs(L[l2] - L[n.level]);
            push(dx, dy, dur, e_hold * dur + (c.b.c1_pump_kj_per_m + c.b.c2_pump_kj_s_per_m2 * v) * dh, l2,
                 {dur, L[n.level], L[l2]});
        }
    }
    if (goal < 0) return false;
    if (T_route) *T_route = nodes[goal].t;
    if (E_route) *E_route = nodes[goal].E;
    out.clear();
    for (int i = goal; i > 0; i = nodes[i].parent) out.push_back(nodes[i].seg);
    std::reverse(out.begin(), out.end());
    return !out.empty();
}

} // namespace

double vzCap(const BalloonModel& b) {
    double v = b.vz_max_mps;
    if (b.pump_power_max_kw > 0.0) {
        const double a = b.c2_pump_kj_s_per_m2, c1 = b.c1_pump_kj_per_m, P = b.pump_power_max_kw;
        const double vp = a > 1e-12 ? (-c1 + std::sqrt(c1 * c1 + 4.0 * a * P)) / (2.0 * a) : P / std::max(c1, 1e-12);
        v = std::min(v, 0.98 * vp);   // stay strictly inside the envelope
    }
    return v;
}

InitialGuess buildInitialGuess(const BalloonModel& b, const WindProfile& wind, const GuessRequest& rq) {
    const Ctx c{b, wind, rq};
    if (rq.cfg.strategy == "linear") return linearGuess(c, "settings.initial_guess.strategy = linear");

    // Altitude grid: regular step + the wind knots inside the envelope + h0.
    std::vector<double> H;
    const double step = std::max(10.0, rq.cfg.altitude_step_m);
    for (double h = b.alt_min_m; h <= b.alt_max_m + 1e-9; h += step) H.push_back(h);
    for (const auto& p : wind.points())
        if (p.altitude_m >= b.alt_min_m && p.altitude_m <= b.alt_max_m) H.push_back(p.altitude_m);
    H.push_back(rq.h0);
    std::sort(H.begin(), H.end());
    H.erase(std::unique(H.begin(), H.end(), [](double a, double q) { return std::abs(a - q) < 1.0; }), H.end());

    // Climb rates: fastest (time references), cheapest (energy references), blended (selection).
    const double v_fast = vzCap(b);
    const double v_cheap = b.c2_pump_kj_s_per_m2 > 1e-12
        ? std::clamp(std::sqrt(b.p_avionics_kw / b.c2_pump_kj_s_per_m2), 0.05, v_fast) : v_fast;
    const double v_sel = (1.0 - rq.alpha) * v_fast + rq.alpha * v_cheap;

    // 3-D wind features: the 2-layer search assumes the wind depends on h only, so it does not apply. The
    // position-aware graph search replaces it, and gives the utopia–nadir references itself by solving the
    // two extreme problems (fastest route, cheapest route).
    if (wind.hasFeatures()) {
        std::vector<Segment> sF, sC, sA;
        double cell = 0, Tf = 0, Ef = 0, Tc = 0, Ec = 0;
        int exF = 0, exC = 0, exA = 0;
        if (!graphSchedule(c, H, v_fast, 0.0, 1.0, 1.0, sF, cell, exF, &Tf, &Ef))
            return linearGuess(c, "3-D wind: the graph search found no route to B");
        const bool okC = graphSchedule(c, H, v_cheap, 1.0, 1.0, 1.0, sC, cell, exC, &Tc, &Ec) ||
                         graphSchedule(c, H, v_fast, 1.0, 1.0, 1.0, sC, cell, exC, &Tc, &Ec);
        if (!okC) { Tc = 3.0 * Tf; Ec = Ef; }
        const double T_rng = std::max(Tc - Tf, 0.1 * Tf), E_rng = std::max(Ef - Ec, 0.1 * std::max(Ec, 1.0));
        const std::vector<Segment>* seg = &sF;
        int ex = exF;
        if (rq.alpha >= 1.0 - 1e-12 && okC) { seg = &sC; ex = exC; }
        else if (rq.alpha > 1e-12) {
            if (graphSchedule(c, H, v_fast, rq.alpha, T_rng, E_rng, sA, cell, exA)) { seg = &sA; ex = exA; }
        }
        double T = 0;
        for (const auto& sg : *seg) T += sg.dur;
        InitialGuess g = sampleSchedule(c, *seg, T);
        g.from_layer_search = true;
        g.T_ref = T_rng;  g.E_ref = E_rng;
        g.T_utopia = Tf;  g.E_utopia = std::max(1.0, Ec);
        std::ostringstream o;
        o << std::fixed << std::setprecision(0) << "graph: Dijkstra route of " << seg->size() << " moves through the 3-D wind field ("
          << wind.features().size() << " feature" << (wind.features().size() > 1 ? "s" : "") << ", cell " << cell << " m, " << ex
          << " states, est. T=" << T << " s, E=" << g.E.back() - rq.E0 << " kJ) [T_min=" << Tf << " s, T(E_min)=" << Tc << " s]";
        g.description = o.str();
        return g;
    }

    // Utopia point (T_min, E_min) and nadir point (T of the cheapest schedule,
    // E of the fastest one) over every candidate geometry.
    struct Scored { Candidate c; double score; };
    std::vector<Scored> cands;
    double T_min = kInfD, E_at_Tmin = kInfD, E_min = kInfD, T_at_Emin = kInfD;
    auto consider = [&](double ha, double hb) {
        Candidate cf, cc, cs;
        if (buildCandidate(c, ha, hb, v_fast, cf) && cf.T < T_min)  { T_min = cf.T; E_at_Tmin = cf.E; }
        if (buildCandidate(c, ha, hb, v_cheap, cc) && cc.E < E_min) { E_min = cc.E; T_at_Emin = cc.T; }
        if (buildCandidate(c, ha, hb, v_sel, cs))   cands.push_back({cs, 0.0});
    };
    for (double ha : H) {
        consider(ha, -1.0);
        for (double hb : H)
            if (std::abs(ha - hb) > 1.0) consider(ha, hb);
    }
    // Graph-search fallback (multi-layer routes through NFZ mazes) with references from the layer search
    // when available (they are NFZ-free utopia values), else from the graph route itself.
    auto graphGuess = [&](const std::string& why, double T_rng, double E_rng) -> std::optional<InitialGuess> {
        std::vector<Segment> seg;
        double cell = 0;
        int expanded = 0;
        if (!graphSchedule(c, H, v_fast, rq.alpha, T_rng, E_rng, seg, cell, expanded)) return std::nullopt;
        double T = 0;
        for (const auto& sg : seg) T += sg.dur;
        InitialGuess g = sampleSchedule(c, seg, T);
        g.from_layer_search = true;
        std::ostringstream o;
        o << std::fixed << std::setprecision(0) << "graph: Dijkstra route of " << seg.size() << " moves (cell " << cell
          << " m, " << expanded << " states, est. T=" << T << " s, E=" << g.E.back() - rq.E0 << " kJ) [" << why << "]";
        g.description = o.str();
        return g;
    };
    const bool layer_stats_ok = !cands.empty() && std::isfinite(T_min) && std::isfinite(E_min);
    if (!layer_stats_ok || rq.cfg.strategy == "graph") {
        const double Tr = layer_stats_ok ? std::max(T_at_Emin - T_min, 0.1 * T_min) : 1.0e4;
        const double Er = layer_stats_ok ? std::max(E_at_Tmin - E_min, 0.1 * E_min) : 1.0e4;
        if (auto g = graphGuess(layer_stats_ok ? "strategy = graph" : "layer search found no schedule reaching B", Tr, Er)) {
            g->T_ref = Tr;  g->E_ref = Er;
            g->T_utopia = layer_stats_ok ? T_min : g->tf;
            g->E_utopia = layer_stats_ok ? E_min : std::max(1.0, g->E.back() - rq.E0);
            return *g;
        }
        return linearGuess(c, "layer search found no schedule reaching B");
    }

    // Range (utopia–nadir) normalisation of the weighted sum: α then spreads evenly
    // along the Pareto front instead of being dominated by the objective with the
    // larger relative spread. Floors keep the references meaningful when the
    // front collapses to a point (fastest schedule = cheapest schedule).
    const double T_rng = std::max(T_at_Emin - T_min, 0.1 * T_min);
    const double E_rng = std::max(E_at_Tmin - E_min, 0.1 * E_min);
    for (auto& s : cands) s.score = (1.0 - rq.alpha) * s.c.T / T_rng + rq.alpha * s.c.E / E_rng;
    std::sort(cands.begin(), cands.end(), [](const Scored& a, const Scored& q) { return a.score < q.score; });

    const size_t max_checks = std::min<size_t>(cands.size(), 400);
    for (size_t i = 0; i < max_checks; ++i) {
        InitialGuess g = sampleSchedule(c, cands[i].c.seg, cands[i].c.T);
        if (!clearOfNfz(rq, g)) continue;
        g.T_ref = T_rng;  g.E_ref = E_rng;
        g.T_utopia = T_min;  g.E_utopia = E_min;
        g.description = cands[i].c.label + (i ? " [" + std::to_string(i) + " better schedules crossed a hard NFZ]" : "");
        g.from_layer_search = true;
        return g;
    }
    if (auto gg = graphGuess("every 2-layer schedule crosses a hard NFZ", T_rng, E_rng)) {
        gg->T_ref = T_rng;  gg->E_ref = E_rng;
        gg->T_utopia = T_min;  gg->E_utopia = E_min;
        return *gg;
    }
    InitialGuess g = sampleSchedule(c, cands.front().c.seg, cands.front().c.T);
    g.T_ref = T_rng;  g.E_ref = E_rng;
    g.T_utopia = T_min;  g.E_utopia = E_min;
    g.description = cands.front().c.label + " [every schedule crosses a hard NFZ: IPOPT must deform it]";
    g.from_layer_search = true;
    return g;
}

} // namespace OB
