// ─────────────────────────────────────────────────────────────────────────────
//  balloonDirectOCP — stratospheric balloon trajectory optimisation
//
//  Direct trapezoidal collocation on the OB::ocp layer, declared exactly like
//  OptiFlightC's UC-OP-UF-07 (useCase7direct_UF.cpp), step by step:
//
//    1. mission data          start / end in NED, hard volumes → polyGrid
//    2. initial guess         layer search through the wind profile (initialGuess.cpp)
//    3. decision vector       VarSpace: tf | v_z | x | y | z | E | s, one scale each
//    4. bounds + x0           real units → vs.toScaled
//    5. cost                  CostModel: α·ΔE/E_ref + (1−α)·tf/tf_ref + β-penalties + soft
//    6. constraints           ConstraintSet: NFZ, GEO, WP-pos, Dynamics, Final, Initial, PumpPower
//    7. exact Hessian         LagrangianHessian (cost + every block)
//    8. solve / output        IPOPT → unscale → TrajectoryNode table + RunSummary
// ─────────────────────────────────────────────────────────────────────────────
#include "balloon/balloonDirectOCP.hpp"

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>

#include "balloon/constraints/waypointUtils.hpp"
#include "balloon/models/atmosphere.hpp"
#include "balloon/models/dynamicsBalloon.hpp"
#include "balloon/ocp/Blocks.hpp"
#include "balloon/ocp/Envelopes.hpp"
#include "balloon/ocp/PointwiseAD.hpp"
#include "balloon/ocp/SetupUtils.hpp"
#include "balloon/utils/runLog.hpp"

namespace OB {

namespace {

bool anyStrictness(const std::vector<double>& s, bool hard) {
    return std::any_of(s.begin(), s.end(), [hard](double v) { return hard ? v >= 1.0 : (v > 0.0 && v < 1.0); });
}
bool anyVolume(const std::vector<VolumeDef>& v, bool hard) {
    return std::any_of(v.begin(), v.end(), [hard](const VolumeDef& d) {
        return hard ? d.strictness >= 1.0 : (d.strictness > 0.0 && d.strictness < 1.0);
    });
}

// Linear interpolation of the initial guess at time t (nodes uniform in time).
double sampleGuess(const InitialGuess& g, const std::vector<double>& v, double t) {
    const int N = static_cast<int>(g.t.size());
    const double q = std::clamp(t / g.tf, 0.0, 1.0) * (N - 1);
    const int k = std::min(N - 2, static_cast<int>(q));
    return v[k] + (q - k) * (v[k + 1] - v[k]);
}

} // namespace

BalloonOCP::BalloonOCP(const BalloonModel& balloon, const InputData& in, const Settings& settings,
                       const OcpOptions& opt)
    : b_(balloon), in_(in), set_(settings), verbose_(opt.verbose) {
    namespace ocp = OB::ocp;
    using G = ocp::CostModel::Group;

    exact_hessian_ = opt.hessian_override.value_or(settings.ipopt.hessian_approximation) == "exact";
    N_ = opt.N_override > 0 ? opt.N_override : (in.N > 0 ? in.N : settings.N_default);
    const int N = N_;

    /* ── 1. Mission data ─────────────────────────────────────────────────── */
    const Vec3   p0 = in.start.coord_ned;            // (0, 0, −h0): origin at the start point
    const double h0 = -p0.z;
    const auto&  pf = in.end.coord_ned;               // pf.z: nullopt → free final altitude
    const double D  = std::hypot(pf.x - p0.x, pf.y - p0.y);
    L_ref_ = std::max(D, 1000.0);

    const bool nfz_hard = anyVolume(in.NFZs, true), nfz_soft = anyVolume(in.NFZs, false);
    const bool geo_hard = anyVolume(in.GEO, true),  geo_soft = anyVolume(in.GEO, false);
    if (!in.NFZs.empty()) nfz_grid_.emplace(in.NFZs);
    if (!in.GEO.empty())  geo_grid_.emplace(in.GEO);
    const auto& C = settings.constraints;

    /* ── 2. Initial guess (physical units) ───────────────────────────────── */
    GuessRequest rq;
    rq.x0 = p0.x; rq.y0 = p0.y; rq.h0 = h0;
    rq.xf = pf.x; rq.yf = pf.y;
    if (pf.z) rq.hf = -*pf.z;
    rq.E0 = in.E0_kj;
    rq.N = N;
    rq.alpha = in.control_time_fuel;
    rq.nfz = nfz_hard ? &*nfz_grid_ : nullptr;
    rq.nfz_defs = &in.NFZs;
    rq.nfz_buffer_m = C.nfz_avoidance_buffer_m;
    rq.cfg = settings.initial_guess;
    guess_ = buildInitialGuess(b_, in.wind, rq);
    if (verbose_) std::cout << "  [GUESS] " << guess_.description << "\n";

    // Multi-phase mesh: every hard waypoint on a fixed node (TimeGrid).
    const int nwp = waypoint::numSVars(in.intermediate);
    std::vector<double> s_ws = in.intermediate.s_warmstart;
    if (static_cast<int>(s_ws.size()) != nwp) {
        s_ws.clear();
        for (int i = 0; i < nwp; ++i) s_ws.push_back((i + 1.0) / (nwp + 1.0));
    }
    const auto phases = ocp::planWaypointPhases(in.intermediate, N, s_ws);
    const int  nph    = phases.phases();

    /* ── 3. Decision vector: layout + scaling ───────────────────────────── */
    const double S_tf = std::max(guess_.tf, 1.0);           // [s]   hours-long flights → O(1)
    const double S_xy = L_ref_;                              // [m]   tens of km → O(1)
    const double S_z  = 1000.0;                              // [m]   altitude in km
    const double S_E  = std::max(guess_.E_utopia, 1.0);      // [kJ]
    const double S_vz = b_.vz_max_mps;                       // [m/s]

    idx_.tf  = vs_.addScalar(S_tf);             // duration of phase 0 (the only one without waypoints)
    idx_.tfx = vs_.addBlock(nph - 1, S_tf);     // durations of phases 1 … nph−1
    idx_.vz  = vs_.addBlock(N, S_vz);
    idx_.x   = vs_.addBlock(N, S_xy);
    idx_.y   = vs_.addBlock(N, S_xy);
    idx_.z   = vs_.addBlock(N, S_z);
    idx_.E   = vs_.addBlock(N, S_E);
    idx_.s   = vs_.addBlock(nwp, 1.0);
    const int NV = vs_.size();

    std::vector<int> tf_cols{idx_.tf};
    for (int p = 1; p < nph; ++p) tf_cols.push_back(idx_.tfx + p - 1);
    grid_ = ocp::TimeGrid(N, tf_cols, phases.node0);

    /* ── 4. Box bounds and initial guess (real units) ───────────────────── */
    x0_.assign(NV, 0.0);
    lb_.assign(NV, -1e19);
    ub_.assign(NV, 1e19);
    auto box = [&](int base, int n, double lo, double hi) {
        std::fill(lb_.begin() + base, lb_.begin() + base + n, lo);
        std::fill(ub_.begin() + base, ub_.begin() + base + n, hi);
    };
    const double tf_lo = in.tf_min_s.value_or(0.05 * guess_.tf);
    const double tf_hi = in.tf_max_s.value_or(20.0 * guess_.tf);
    for (int p = 0; p < nph; ++p) box(grid_.col(p), 1, tf_lo * phases.phaseFrac(p), tf_hi);
    box(idx_.vz, N, -b_.vz_max_mps, b_.vz_max_mps);
    box(idx_.x,  N, std::min(p0.x, pf.x) - 3.0 * L_ref_, std::max(p0.x, pf.x) + 3.0 * L_ref_);
    box(idx_.y,  N, std::min(p0.y, pf.y) - 3.0 * L_ref_, std::max(p0.y, pf.y) + 3.0 * L_ref_);
    box(idx_.z,  N, -b_.alt_max_m, -b_.alt_min_m);          // h = −z ∈ [h_min, h_max]
    box(idx_.E,  N, in.E0_kj, b_.energy_max_kj);            // Ė > 0: E is increasing
    box(idx_.s,  nwp, 0.0, 1.0);
    for (int i = 0; i < nwp; ++i)                            // hard waypoint: s fixed on its node
        if (phases.wp_node[i] >= 0) box(idx_.s + i, 1, phases.wp_node[i] / (N - 1.0), phases.wp_node[i] / (N - 1.0));

    for (int p = 0; p < nph; ++p) x0_[grid_.col(p)] = guess_.tf * phases.phaseFrac(p);
    for (int i = 0; i < N; ++i) {
        const double t = phases.nodeFrac(i) * guess_.tf;
        x0_[idx_.vz + i] = std::clamp(sampleGuess(guess_, guess_.vz, t), -b_.vz_max_mps, b_.vz_max_mps);
        x0_[idx_.x + i]  = sampleGuess(guess_, guess_.x, t);
        x0_[idx_.y + i]  = sampleGuess(guess_, guess_.y, t);
        x0_[idx_.z + i]  = std::clamp(sampleGuess(guess_, guess_.z, t), -b_.alt_max_m, -b_.alt_min_m);
        x0_[idx_.E + i]  = std::clamp(sampleGuess(guess_, guess_.E, t), in.E0_kj, b_.energy_max_kj);
    }
    for (int i = 0; i < nwp; ++i)
        x0_[idx_.s + i] = phases.wp_node[i] >= 0 ? phases.wp_node[i] / (N - 1.0) : s_ws[i];

    vs_.toScaled(x0_);
    vs_.toScaled(lb_);
    vs_.toScaled(ub_);
    for (int i = 0; i < NV; ++i) { if (lb_[i] < -1e18) lb_[i] = -1e19; if (ub_[i] > 1e18) ub_[i] = 1e19; }

    /* ── 5. Cost ─────────────────────────────────────────────────────────── */
    // Mission references (α-independent, from the layer search): utopia–nadir
    // ranges ΔT = T(cheapest) − T_min, ΔE = E(fastest) − E_min, so that α spreads
    // evenly along the time/energy Pareto front. CostModel works in SCALED
    // variables, so the references are divided by the scales.
    const double alpha  = in.control_time_fuel;
    const double dt_nom = (guess_.T_utopia / S_tf) / (N - 1);
    const auto&  P      = settings.penalties;
    cost_.emplace(N, idx_.tf, idx_.E, alpha, dt_nom);
    cost_->setTimeGrid(grid_);
    cost_->smoothness("dvz", idx_.vz, P.w_dvz, G::Control)
          .magnitude ("vz2", idx_.vz, P.w_vz2, G::Control)
          .smoothness("dz",  idx_.z,  P.w_dz,  G::State);
    cost_->calibrateFixed(guess_.T_ref / S_tf, guess_.E_ref / S_E);
    {   // β → group weight: fixed share of the cost at unit penalty (UC-OP-UF-07 mapping)
        const auto&  bm    = settings.beta_mapping;
        const double share = std::clamp(bm.penalty_max_share, 0.0, 0.95);
        const double k     = share / (1.0 - share);
        cost_->setGroupWeight(G::Control, k * ocp::powerGate(in.beta_control, bm.gamma_control));
        cost_->setGroupWeight(G::State,   k * ocp::powerGate(in.beta_state,   bm.gamma_state));
    }
    const ocp::PositionCols pos{idx_.x, idx_.y, ocp::TrajCol::var(idx_.z)};
    if (nfz_soft || geo_soft || anyStrictness(in.intermediate.strictness, false)) {
        soft_.emplace(vs_, N, pos, idx_.s, in,
                      geo_soft ? &*geo_grid_ : nullptr, nfz_soft ? &*nfz_grid_ : nullptr,
                      ocp::DomainSoftCost::Weights{settings.soft.coverage, settings.soft.avoidance,
                                                   settings.soft.intermediates},
                      L_ref_, C.soft_influence_m, L_ref_);
        cost_->setSoftCost(&*soft_);
    }

    /* ── 6. Constraints (add order = row order) ─────────────────────────── */
    if (nfz_hard) cs_.add<ocp::NfzBlock>(vs_, N, pos, *nfz_grid_, in.NFZs, C.nfz_avoidance_buffer_m, L_ref_);
    if (geo_hard) cs_.add<ocp::GeoBlock>(vs_, N, pos, *geo_grid_, in.GEO, C.geo_containment_buffer_m, L_ref_);
    if (anyStrictness(in.intermediate.strictness, true))
        cs_.add<ocp::WpPosBlock>(vs_, N, in.intermediate, pos, idx_.s, L_ref_).setFixedNodes(phases.wp_node);

    // Collocation defects: residual from dynBalloon_t<double>, derivatives from the CppAD tape.
    const std::vector<int> z_cols{idx_.x, idx_.y, idx_.z, idx_.E};
    const std::vector<int> u_cols{idx_.vz};
    dyn_jac_.build(b_, in.wind.points(), {S_xy, S_xy, S_z, S_E}, {S_vz}, N, S_tf, z_cols, u_cols, idx_.tf);
    auto& dyn = cs_.add<ocp::DynamicsBlock>(
        vs_, grid_, z_cols, u_cols,
        [this](const std::vector<double>& zk, const std::vector<double>& zk1,
               const std::vector<double>& uk, const std::vector<double>& uk1, double dt) {
            const auto fk  = dynBalloon_t<double>(zk,  uk,  b_, in_.wind.points());
            const auto fk1 = dynBalloon_t<double>(zk1, uk1, b_, in_.wind.points());
            std::vector<double> pred(kNz);
            for (int i = 0; i < kNz; ++i) pred[i] = zk[i] + 0.5 * dt * (fk[i] + fk1[i]);
            return pred;
        },
        [this](const double* xs, int k, double tf_in, double* jac) { dyn_jac_.jacobianInto(xs, k, tf_in, jac); });
    dyn.setJacobianPattern(dyn_jac_.jacobianPattern());
    dyn.setHessian([this](const double* xs, int k, double tf_in, const double* w, double* hes) {
                       dyn_jac_.hessianInto(xs, k, tf_in, w, hes);
                   },
                   dyn_jac_.hessianPattern());

    // Final point: horizontal position always; altitude only when the input gives it.
    auto& fin = cs_.add<ocp::PinBlock>("Final", vs_);
    fin.pin(idx_.x + N - 1, pf.x, L_ref_).pin(idx_.y + N - 1, pf.y, L_ref_);
    if (pf.z) fin.pin(idx_.z + N - 1, *pf.z, S_z);

    // Initial state.
    cs_.add<ocp::PinBlock>("Initial", vs_)
        .pin(idx_.x, p0.x, L_ref_).pin(idx_.y, p0.y, L_ref_).pin(idx_.z, p0.z, S_z).pin(idx_.E, in.E0_kj, S_E);

    // Pump power envelope (per node, derivatives by CppAD).
    if (b_.pump_power_max_kw > 0.0) {
        using Env = ocp::PumpPowerEnvelope;
        const Env env{b_};
        cs_.add<ocp::PointwiseADBlock<Env>>("PumpPower", vs_, N, std::array<int, 1>{idx_.vz}, env, Env::lo, env.hi());
    }

    cs_.bounds(gl_, gu_);
    if (verbose_) cs_.printLayout();

    /* ── 7. Exact Hessian of the Lagrangian ──────────────────────────────── */
    lag_.emplace(cs_, *cost_);
}

std::vector<double> BalloonOCP::solve(SolverOutcome& out) {
    auto costFn = [this](const std::vector<double>& x) { return cost_->value(x); };
    auto gradFn = [this](const std::vector<double>& x) { return cost_->gradient(x); };
    return solve_problem(x0_, lb_, ub_, gl_, gu_, costFn, gradFn, cs_.evalFn(), cs_.jacobianFn(),
                         &out, set_.ipopt, exact_hessian_ ? &lag_->fn() : nullptr, cs_.nonZeros());
}

std::vector<TrajectoryNode> BalloonOCP::trajectory(const std::vector<double>& xs) const {
    const std::vector<double> xr = vs_.unscale(xs);
    const std::vector<double> t  = grid_.nodeTimes(xr.data());
    std::vector<TrajectoryNode> nodes(N_);
    for (int k = 0; k < N_; ++k) {
        auto& n = nodes[k];
        n.t  = t[k];
        n.x  = xr[idx_.x + k];
        n.y  = xr[idx_.y + k];
        n.z  = xr[idx_.z + k];
        n.alt_m = -n.z;
        n.E_kj  = xr[idx_.E + k];
        n.vz_cmd = xr[idx_.vz + k];
        const Vec3 w = in_.wind.consultateWindAtAltitude(n.alt_m);
        n.wx = w.x; n.wy = w.y; n.wz = w.z;
        n.ground_speed = std::hypot(w.x, w.y);
        n.power_kw = balloonPower_t(n.vz_cmd, b_);
        n.T_K  = atmosphere::temperature(n.alt_m);
        n.P_Pa = atmosphere::pressure(n.alt_m);
        n.rho  = atmosphere::density(n.alt_m);
        const GeodeticPoint g = GeoUtils::nedToGeodetic(in_.ref_geo, LocalNED{n.x, n.y, n.z});
        n.lat = g.lat; n.lon = g.lon;
    }
    return nodes;
}

RunSummary BalloonOCP::summarize(const std::vector<double>& xs, const SolverOutcome& out) const {
    RunSummary s;
    s.case_name  = in_.case_name;
    s.model_name = b_.name;
    s.ok = out.ok; s.status = out.raw_status; s.flag = out.flag;
    s.hessian = exact_hessian_ ? "exact" : "limited-memory";
    s.iterations = out.iterations; s.solve_time_s = out.solve_time_s; s.objective = out.objective;
    s.N = N_; s.n_vars = vs_.size(); s.n_cons = cs_.rows(); s.jac_nnz = cs_.nonZeros();
    s.hess_nnz = lag_->nonZeros();
    s.alpha = in_.control_time_fuel;
    s.initial_guess = guess_.description;

    const auto nodes = trajectory(xs);
    s.tf_s   = nodes.back().t;
    s.E_f_kj = nodes.back().E_kj;
    s.E_pump_kj = s.E_f_kj - nodes.front().E_kj - b_.p_avionics_kw * s.tf_s;
    s.alt_min_m = s.alt_max_m = nodes.front().alt_m;
    for (size_t k = 0; k < nodes.size(); ++k) {
        s.alt_min_m = std::min(s.alt_min_m, nodes[k].alt_m);
        s.alt_max_m = std::max(s.alt_max_m, nodes[k].alt_m);
        if (k) s.climb_total_m += std::abs(nodes[k].alt_m - nodes[k - 1].alt_m);
    }
    s.final_pos_error_m = std::hypot(nodes.back().x - in_.end.coord_ned.x, nodes.back().y - in_.end.coord_ned.y);

    const auto g = cs_.eval(xs);
    for (size_t i = 0; i < g.size(); ++i)
        s.max_constraint_violation = std::max({s.max_constraint_violation, gl_[i] - g[i], g[i] - gu_[i]});

    s.nfz_min_clearance_m = std::numeric_limits<double>::infinity();
    if (nfz_grid_) {
        const auto& hss = nfz_grid_->getHalfSpaces();
        for (size_t j = 0; j < hss.size(); ++j) {
            if (in_.NFZs[j].strictness < 1.0) continue;
            for (const auto& n : nodes) {
                double m = -std::numeric_limits<double>::infinity();
                for (const auto& h : hss[j]) m = std::max(m, h.nx * n.x + h.ny * n.y + h.nz * n.z - h.d);
                s.nfz_min_clearance_m = std::min(s.nfz_min_clearance_m, m);
            }
        }
    }

    const auto bd = cost_->breakdown(xs);
    s.J_time_term = bd.J_time_term; s.J_energy_term = bd.J_energy_term;
    s.P_control = bd.group[0]; s.P_state = bd.group[1]; s.J_soft = bd.J_soft;
    return s;
}

BalloonRun balloonDirectOCP(const BalloonModel& balloon, const InputData& in, const Settings& settings,
                            const OcpOptions& opt) {
    runlog::StageScope stage("Balloon OCP");
    if (opt.verbose)
        std::cout << "\n╔══════════════════════════════════════════════════╗\n"
                  <<   "║      STRATOSPHERIC BALLOON OPTIMIZER (OCP)       ║\n"
                  <<   "╚══════════════════════════════════════════════════╝\n";

    BalloonOCP ocp(balloon, in, settings, opt);
    if (opt.verbose)
        std::cout << "  [OCP] N = " << ocp.N() << ", " << ocp.vs().size() << " variables, "
                  << ocp.cs().rows() << " constraints, Jacobian nnz = " << ocp.cs().nonZeros()
                  << ", Hessian nnz = " << ocp.lagrangian().nonZeros() << ", alpha = " << in.control_time_fuel << "\n";

    if (settings.checks.jacobian) ocp.cs().checkJacobian(ocp.x0(), 1e-6, 1e-4, false);
    if (settings.checks.hessian) {
        std::vector<double> lam(ocp.gl().size());
        for (size_t i = 0; i < lam.size(); ++i) lam[i] = 1.0 + 0.5 * std::sin(1.3 * i);   // generic multipliers
        ocp.lagrangian().check(ocp.x0(), 0.7, lam);
    }

    BalloonRun run;
    const std::vector<double> sol = ocp.solve(run.outcome);
    run.nodes   = ocp.trajectory(sol);
    run.summary = ocp.summarize(sol, run.outcome);
    return run;
}

} // namespace OB
