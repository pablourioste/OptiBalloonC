// ─────────────────────────────────────────────────────────────────────────────
//  Phase-4 gate: end-to-end solves of the three reference scenarios
//
//    01_wind_shear_basic      Solve_Succeeded, < 40 iterations, violation < 1e-5,
//                             the balloon leaves 18 km and "surfs" the 20–21 km
//                             northward layer.
//    02_pareto_time_energy    α ∈ {0, 0.5, 1}: every solve succeeds and the
//                             trade-off is monotone (t_f ↑, E_f ↓ with α).
//    03_nfz_avoidance_3d      hard NFZ respected (clearance ≥ buffer − tol) and
//                             the route goes NORTH before crossing the NFZ's
//                             longitude band (layer order swapped w.r.t. 01).
//    04_climb_and_descend     α=0 climbs to the fast layer and comes back down; α=1 stays low.
//    05_nfz_maze_ascent       4 NFZ prisms on an ascending staircase: needs the graph guess.
//    06_vortex_gyre_3d        3-D wind field (cyclonic gyre between A and B): the route is a U-shaped
//                             detour round its south flank, much faster than the straight 1-D flight.
//  Each run goes through balloonDirectOCP(), exactly what main() does.
// ─────────────────────────────────────────────────────────────────────────────
#include <cmath>
#include <cstdio>
#include <optional>

#include "testHelpers.hpp"
#include "balloon/balloonDirectOCP.hpp"

using namespace OB;

namespace {

// n_nodes > 0 pins N (so the thresholds below do not depend on the N written in the case file).
// flat_1d drops the 3-D wind features (the CLI's --no_wind_features): the 1-D background profile only.
BalloonRun runCase(const char* file, std::optional<double> alpha = std::nullopt, int n_nodes = 0, bool flat_1d = false) {
    auto m = obtest::loadMission(file, alpha);
    if (flat_1d) m->in.wind.clearFeatures();
    OcpOptions opt;
    opt.verbose = false;
    opt.N_override = n_nodes;
    BalloonRun r = balloonDirectOCP(m->balloon, m->in, m->settings, opt);
    const auto& s = r.summary;
    std::printf("      %-28s α=%.2f  %-24s it=%3d  tf=%8.1f s  E_f=%8.1f kJ  h=[%.0f, %.0f] m"
                "  viol=%.1e  |Δp_f|=%.2e m\n",
                file, s.alpha, s.status.c_str(), s.iterations, s.tf_s, s.E_f_kj,
                s.alt_min_m, s.alt_max_m, s.max_constraint_violation, s.final_pos_error_m);
    return r;
}

void checkSucceeded(const BalloonRun& r) {
    OB_CHECK(r.outcome.ok);
    OB_CHECK(r.summary.status == "Solve_Succeeded");
    OB_CHECK(r.summary.max_constraint_violation < 1e-5);
    OB_CHECK(r.summary.final_pos_error_m < 1.0);
    OB_CHECK(r.nodes.size() == static_cast<size_t>(r.summary.N));
}

} // namespace

OB_TEST(scenarios, case01_wind_shear_basic) {
    const BalloonRun r = runCase("01_wind_shear_basic.json");
    checkSucceeded(r);
    OB_CHECK(r.summary.iterations > 0 && r.summary.iterations < 40);
    // starts at 18 km, must climb into the northward 20–21.5 km layer
    OB_CHECK_NEAR(r.nodes.front().alt_m, 18000.0, 1e-3);
    OB_CHECK(r.summary.alt_max_m > 20000.0);
    OB_CHECK(r.summary.alt_min_m > 16000.0 - 1.0);
    OB_CHECK(r.summary.alt_max_m < 25000.0 + 1.0);
    // energy can only grow (E is consumed energy) and stays below capacity
    OB_CHECK(r.summary.E_f_kj > r.nodes.front().E_kj);
    // pump power envelope respected everywhere
    for (const auto& n : r.nodes) OB_CHECK(n.power_kw - 0.05 <= 2.0 + 1e-3);
}

OB_TEST(scenarios, case02_pareto_alpha_sweep) {
    const double alphas[3] = {0.0, 0.5, 1.0};
    double tf[3], E[3];
    for (int i = 0; i < 3; ++i) {
        const BalloonRun r = runCase("02_pareto_time_energy.json", alphas[i]);
        checkSucceeded(r);
        tf[i] = r.summary.tf_s;
        E[i]  = r.summary.E_f_kj;
    }
    // monotone trade-off along the front (small slack for solver tolerance)
    OB_CHECK(tf[0] <= tf[1] + 1.0);
    OB_CHECK(tf[1] <= tf[2] + 1.0);
    OB_CHECK(E[0] >= E[1] - 1.0);
    OB_CHECK(E[1] >= E[2] - 1.0);
    // and the extremes are genuinely different solutions
    OB_CHECK(tf[2] > 1.2 * tf[0]);
    OB_CHECK(E[0] > 1.5 * E[2]);
}

OB_TEST(scenarios, case03_nfz_avoidance_3d) {
    auto m = obtest::loadMission("03_nfz_avoidance_3d.json");
    OB_CHECK(m->in.NFZs.size() == 1);
    const double buffer = m->settings.constraints.nfz_avoidance_buffer_m;

    const BalloonRun r = runCase("03_nfz_avoidance_3d.json");
    checkSucceeded(r);
    OB_CHECK(r.summary.iterations < 100);
    OB_CHECK(r.summary.nfz_min_clearance_m >= buffer - 5.0);

    // NFZ footprint: lat [41.33, 41.62], lon [2.62, 2.98]. Every node inside the
    // NFZ's longitude band must be north of it (the "north first" detour).
    int in_band = 0;
    for (const auto& n : r.nodes) {
        if (n.lon > 2.62 && n.lon < 2.98) {
            ++in_band;
            OB_CHECK(n.lat > 41.62);
        }
    }
    OB_CHECK(in_band > 0);
}

OB_TEST(scenarios, case04_climb_and_descend) {
    const BalloonRun fast = runCase("04_climb_and_descend.json", 0.0);
    const BalloonRun cheap = runCase("04_climb_and_descend.json", 1.0);
    checkSucceeded(fast);
    checkSucceeded(cheap);
    // min time: climbs into the 20.5-21.5 km layer and returns to 17 km (final altitude is fixed)
    OB_CHECK(fast.summary.alt_max_m > 20000.0);
    OB_CHECK_NEAR(fast.nodes.back().alt_m, 17000.0, 1.0);
    OB_CHECK(fast.summary.tf_s < 8000.0);
    // min energy: climbing and descending costs far more than drifting slowly at 17 km
    OB_CHECK(cheap.summary.alt_max_m < 17100.0);
    OB_CHECK(cheap.summary.tf_s > 2.5 * fast.summary.tf_s);
    OB_CHECK(fast.summary.E_f_kj > 4.0 * cheap.summary.E_f_kj);
}

OB_TEST(scenarios, case05_nfz_maze_ascent) {
    auto m = obtest::loadMission("05_nfz_maze_ascent.json");
    OB_CHECK(m->in.NFZs.size() == 4);
    const double buffer = m->settings.constraints.nfz_avoidance_buffer_m;
    const BalloonRun r = runCase("05_nfz_maze_ascent.json", std::nullopt, 120);
    checkSucceeded(r);
    OB_CHECK(r.summary.iterations < 100);
    OB_CHECK(r.summary.initial_guess.rfind("graph:", 0) == 0);   // 2-layer search cannot solve this maze
    OB_CHECK(r.summary.nfz_min_clearance_m >= buffer - 5.0);
    OB_CHECK_NEAR(r.nodes.front().alt_m, 16500.0, 1e-3);
    OB_CHECK_NEAR(r.nodes.back().alt_m, 22500.0, 1.0);
}

OB_TEST(scenarios, case06_vortex_gyre_3d) {
    auto m = obtest::loadMission("06_vortex_gyre_3d.json");
    OB_CHECK(m->in.wind.features().size() == 1);
    OB_CHECK_NEAR(m->in.end.coord_ned.x, 0.0, 0.01);              // B due east of A (north = 0 exactly)
    OB_CHECK_NEAR(m->in.end.coord_ned.y, 80000.0, 0.01);
    const BalloonRun gyre = runCase("06_vortex_gyre_3d.json", 0.0, 120);
    const BalloonRun flat = runCase("06_vortex_gyre_3d.json", 0.0, 120, true);
    const BalloonRun cheap = runCase("06_vortex_gyre_3d.json", 1.0, 120);
    checkSucceeded(gyre);
    checkSucceeded(flat);
    checkSucceeded(cheap);
    OB_CHECK(gyre.summary.initial_guess.rfind("graph:", 0) == 0);  // 3-D wind: position-aware graph guess
    // With the gyre the flight is a U-shaped detour round the south flank: far from the straight line A→B ...
    double min_north = 0.0, max_gs = 0.0;
    for (const auto& n : gyre.nodes) { min_north = std::min(min_north, n.x); max_gs = std::max(max_gs, n.ground_speed); }
    OB_CHECK(min_north < -20000.0);
    OB_CHECK(max_gs > 15.0);                                       // rides ~25 m/s jet, background is ≤ 4 m/s
    // ... and much faster (and cheaper) than the 1-D flight, which stays on the line (no north wind at all).
    double flat_dev = 0.0;
    for (const auto& n : flat.nodes) flat_dev = std::max(flat_dev, std::abs(n.x));
    OB_CHECK(flat_dev < 1.0);
    OB_CHECK(gyre.summary.tf_s < 0.5 * flat.summary.tf_s);
    OB_CHECK(gyre.summary.E_f_kj < flat.summary.E_f_kj);
    // min-energy: the gyre still pays (it is faster AND needs less climbing than the 22 km cruise of the flat run)
    OB_CHECK(cheap.summary.E_f_kj < 0.5 * gyre.summary.E_f_kj);
    OB_CHECK(cheap.summary.tf_s > gyre.summary.tf_s);
}
