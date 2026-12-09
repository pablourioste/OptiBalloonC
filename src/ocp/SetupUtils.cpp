// Copied from OptiFlightC/src/ocp/SetupUtils.cpp (WaypointPhases / planWaypointPhases only).
#include "balloon/ocp/SetupUtils.hpp"

#include <iostream>

#include "balloon/constraints/waypointUtils.hpp"

namespace OB::ocp {

// ── WaypointPhases ───────────────────────────────────────────────────────────
double WaypointPhases::nodeFrac(int i) const {
    int p = 0;
    while (p + 1 < phases() && i > node0[p + 1]) ++p;
    return frac[p] + phaseFrac(p) * (i - node0[p]) / static_cast<double>(node0[p + 1] - node0[p]);
}

WaypointPhases planWaypointPhases(const OB::Intermediate& wp, int N, const std::vector<double>& time_frac) {
    WaypointPhases P;
    const int nwp = waypoint::numSVars(wp);
    P.wp_node.assign(nwp, -1);
    P.node0 = {0, N - 1};
    P.frac  = {0.0, 1.0};

    // Hard waypoints, in time order.
    std::vector<std::pair<double, int>> hard;
    for (int i = 0; i < nwp; ++i)
        if (wp.strictness[i] == 1.0)
            hard.push_back({std::clamp(i < static_cast<int>(time_frac.size()) ? time_frac[i]
                                                                               : (i + 1.0) / (nwp + 1.0),
                                       0.0, 1.0), i});
    const int m = static_cast<int>(hard.size());
    if (m == 0) return P;
    if (N - 1 < 2 * (m + 1)) {
        std::cout << "  [PHASES] N = " << N << " too small for " << m
                  << " hard waypoints (2 steps per phase): waypoints keep a free s\n";
        return P;
    }
    std::stable_sort(hard.begin(), hard.end());

    // Boundary nodes: nearest node to each time fraction, at least 2 steps apart.
    std::vector<int> k(m);
    for (int j = 0; j < m; ++j) k[j] = static_cast<int>(std::lround(hard[j].first * (N - 1)));
    for (int j = 0; j < m; ++j) k[j] = std::max(k[j], (j ? k[j - 1] : 0) + 2);
    for (int j = m - 1; j >= 0; --j) k[j] = std::min(k[j], (j + 1 < m ? k[j + 1] : N - 1) - 2);

    P.node0 = {0};
    P.frac  = {0.0};
    for (int j = 0; j < m; ++j) {
        P.node0.push_back(k[j]);
        // Keep the warm-start fraction (the waypoint node samples the warm start
        // at the waypoint time); fall back to the node fraction if out of order.
        double f = hard[j].first;
        if (!(f > P.frac.back() + 1e-6) || !(f < 1.0 - 1e-6)) f = static_cast<double>(k[j]) / (N - 1);
        P.frac.push_back(f);
        P.wp_node[hard[j].second] = k[j];
    }
    P.node0.push_back(N - 1);
    P.frac.push_back(1.0);

    std::cout << "  [PHASES] " << m + 1 << " phases, boundary nodes:";
    for (int j = 0; j < m; ++j) std::cout << " " << k[j];
    std::cout << " (N = " << N << ")\n";
    return P;
}

} // namespace OB::ocp
