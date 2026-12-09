#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  Setup helpers (subset of OptiFlightC/include/mms/ocp/SetupUtils.hpp)
//
//  Kept: the multi-phase mesh planner for hard waypoints (WaypointPhases /
//  planWaypointPhases, verbatim) and the β gate. Dropped: DEM context, heading
//  unwrapping/windows, FC resampling and the status pipeline (aircraft-only).
// ─────────────────────────────────────────────────────────────────────────────
#include <algorithm>
#include <cmath>
#include <vector>

#include "balloon/io/inputData.hpp"

namespace OB::ocp {

// ── Multi-phase mesh from the hard intermediate waypoints ───────────────────
// Each hard waypoint (strictness == 1) sits on a fixed node and closes a phase
// with its own duration (TimeGrid): its s-variable is fixed to node/(N − 1), so
// the waypoint rows read that node exactly instead of interpolating. Soft
// waypoints keep a free s. Phases get nodes in proportion to their duration in
// the initial guess (≥ 2 steps each); with no hard waypoint there is one phase.
struct WaypointPhases {
    std::vector<int>    node0;     // first node of each phase, then N − 1
    std::vector<double> frac;      // time fraction of each boundary: 0, f_1, …, 1
    std::vector<int>    wp_node;   // per s-variable: its node, or −1 (soft, s stays free)

    int phases() const { return static_cast<int>(node0.size()) - 1; }
    double nodeFrac(int i) const;
    double phaseFrac(int p) const { return frac[p + 1] - frac[p]; }
};

// time_frac: time fraction of every s-variable in the initial guess.
WaypointPhases planWaypointPhases(const OB::Intermediate& wp, int N, const std::vector<double>& time_frac);

// β gate: β^γ, β clamped to [0, 1] (same as OptiFlightC powerGate).
inline double powerGate(double b, double gamma) { return std::pow(std::clamp(b, 0.0, 1.0), std::max(1e-6, gamma)); }

} // namespace OB::ocp
