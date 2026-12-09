#include "balloon/models/initialGuess.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <limits>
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
            const Vec3 w = W(c, hm);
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
    if (cands.empty() || !std::isfinite(T_min) || !std::isfinite(E_min))
        return linearGuess(c, "layer search found no schedule reaching B");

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
    InitialGuess g = sampleSchedule(c, cands.front().c.seg, cands.front().c.T);
    g.T_ref = T_rng;  g.E_ref = E_rng;
    g.T_utopia = T_min;  g.E_utopia = E_min;
    g.description = cands.front().c.label + " [every schedule crosses a hard NFZ: IPOPT must deform it]";
    g.from_layer_search = true;
    return g;
}

} // namespace OB
