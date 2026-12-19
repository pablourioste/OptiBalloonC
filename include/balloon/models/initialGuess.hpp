#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  Initial guess of the balloon OCP ("layer_mix" warm start)
//
//  the base optimiser warm-starts with Hybrid A* (Dubins kinematics, turn radius) —
//  meaningless for a vehicle whose horizontal motion is the wind's. Instead:
//
//   1. Layer search. A balloon that spends t_a at altitude h_a and t_b at h_b
//      travels t_a·W(h_a) + t_b·W(h_b) (+ the drift accumulated while changing
//      altitude). For every pair (h_a, h_b) of an altitude grid, and both visiting
//      orders, solve that 2×2 linear system for t_a, t_b ≥ 0 so the balloon ends
//      exactly at B; single-layer schedules are tried as well. Each feasible
//      schedule gets an estimated time T and energy E.
//   2. Selection. score = (1 − α)·T/T_ref + α·E/E_ref with the utopia–nadir ranges
//      T_ref = T(cheapest) − T_min, E_ref = E(fastest) − E_min over all candidates
//      (also returned: they are the α-independent references of CostModel).
//      Candidates whose nodes enter a hard NFZ are discarded (best-first).
//   3. Nodes. The chosen altitude schedule is integrated forward through the real
//      wind (sub-stepped), the small residual drift is distributed linearly in
//      time so x(t_f) = B exactly, and E(t) is integrated from Ė.
//
//  Graph fallback. When no 2-layer schedule clears the hard NFZs (a maze that needs
//  a staircase of 3+ layers) — or with strategy = "graph" — a Dijkstra search over
//  (position cell, altitude level) with "hold" / "one level up/down" moves, discarding
//  moves that enter an NFZ, gives a multi-layer route (balloon analogue of Hybrid A*).
//
//  3-D wind (wind_features): the layer search does not apply (the wind depends on x, y too), so the
//  graph search is used always, integrating the drift through W(x, y, h) and solving its own
//  fastest / cheapest routes for the utopia–nadir references.
//
//  "linear" strategy: straight line A→B at the start altitude (the classic
//  cold start; may land in a poor local minimum when no single layer points
//  to B — see docs/3.initial_guess.md).
// ─────────────────────────────────────────────────────────────────────────────
#include <optional>
#include <string>
#include <vector>

#include "balloon/constraints/polyGrid.hpp"
#include "balloon/io/inputData.hpp"
#include "balloon/io/settings.hpp"
#include "balloon/models/balloonModel.hpp"
#include "balloon/models/windParametrization.hpp"

namespace OB {

struct GuessRequest {
    double x0 = 0, y0 = 0, h0 = 0;          // start (NED x, y; altitude MSL)
    double xf = 0, yf = 0;                  // target (NED x, y)
    std::optional<double> hf;               // target altitude (nullopt → free)
    double E0 = 0;                          // initial energy [kJ]
    int    N  = 80;
    double alpha = 0;                       // control_time_fuel
    const polyGrid*               nfz = nullptr;        // hard NFZs to avoid (may be nullptr)
    const std::vector<VolumeDef>* nfz_defs = nullptr;
    double                        nfz_buffer_m = 0;
    InitialGuessSettings          cfg;
};

struct InitialGuess {
    double tf = 0;                                     // [s]
    std::vector<double> t, x, y, z, E, vz;             // N nodes, physical units (z = −h)
    // Cost references (α-independent): utopia–nadir ranges of the layer search,
    // T_ref = T(cheapest) − T_min, E_ref = E(fastest) − E_min  [s], [kJ]
    double T_ref = 0, E_ref = 0;
    double T_utopia = 0, E_utopia = 0;                 // T_min, E_min of the layer search (used as scales)
    std::string description;                           // human-readable schedule
    bool from_layer_search = false;
};

// Maximum |v_z| [m/s] allowed by the box bound and (if active) the pump power limit.
double vzCap(const BalloonModel& b);

InitialGuess buildInitialGuess(const BalloonModel& b, const WindProfile& wind, const GuessRequest& rq);

} // namespace OB
