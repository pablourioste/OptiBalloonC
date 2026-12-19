#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  checkInput — pre-solve sanity checks (parallel to the base optimiser checkInput.cpp)
//
//  Errors make the mission ill-posed (the solver would fail for a reason that
//  can be stated up front); warnings flag likely trouble. The most useful check
//  for a balloon is REACHABILITY: a balloon without propulsion can only move
//  along positive combinations of the wind vectors it can reach, so the target
//  direction A→B must lie inside the cone spanned by {W(h) : h ∈ [h_min, h_max]}.
// ─────────────────────────────────────────────────────────────────────────────
#include <string>
#include <vector>

#include "balloon/io/inputData.hpp"
#include "balloon/models/balloonModel.hpp"

namespace OB {

struct InputCheck {
    std::vector<std::string> errors;
    std::vector<std::string> warnings;
    bool ok() const { return errors.empty(); }
};

// in must already be converted to NED (transformInputDataToNed).
InputCheck checkInput(const InputData& in, const BalloonModel& b, int N);

// True if the horizontal direction (dx, dy) is a positive combination of the
// winds sampled every `step_m` in [h_min, h_max].
bool directionInWindCone(const WindProfile& wind, double h_min, double h_max,
                         double dx, double dy, double step_m = 50.0);

} // namespace OB
