#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  Per-node envelope functors for PointwiseADBlock
//  (parallel to OptiFlightC/include/mms/ocp/Envelopes.hpp: EnvelopeUF07, …)
//
//  Each functor is written ONCE, templated on T; PointwiseADBlock tapes it with
//  CppAD and derives its Jacobian and Hessian automatically. Inputs are REAL
//  (unscaled) values, read node by node from the columns given to the block.
// ─────────────────────────────────────────────────────────────────────────────
#include <array>
#include <limits>

#include "balloon/models/balloonModel.hpp"
#include "balloon/models/dynamicsBalloon.hpp"
#include "balloon/ocp/PointwiseAD.hpp"

namespace OB::ocp {

// Pump power limit:  P_pump(v_z) = c1·√(v_z² + ε²) + c2·v_z²  ≤  P_pump,max   [kW]
// Input: v_z [m/s]. Active only when the balloon file sets pump_power_max_kw > 0.
// With the Loon-like defaults (c1 = 0.8, c2 = 0.5, P_max = 2 kW) it caps |v_z| at
// ≈ 1.35 m/s, i.e. tighter than the 1.5 m/s box bound: the box limits the
// mechanism, the envelope limits the electrical budget.
struct PumpPowerEnvelope {
    static constexpr int n_in = 1, n_out = 1;
    BalloonModel b;

    template <class T>
    void operator()(const T* in, T* out) const {
        out[0] = pumpPower_t(in[0], b);
    }

    static constexpr std::array<double, 1> lo{-1e19};   // IPOPT: ≤ −1e19 means −∞
    std::array<double, 1> hi() const { return {b.pump_power_max_kw}; }
};

} // namespace OB::ocp
