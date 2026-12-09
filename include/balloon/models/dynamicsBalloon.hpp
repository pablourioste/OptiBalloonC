#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  Level-1 balloon dynamics (superpressure balloon with ballonet pump)
//
//      state    z = [x, y, z, E]ᵀ    x, y, z NED [m] (h = −z MSL), E energy [kJ]
//      control  u = [v_z]ᵀ           commanded vertical speed, NED [m/s]
//                                    (v_z < 0 climbs, v_z > 0 descends)
//
//      ẋ = W_x(x, y, h)
//      ẏ = W_y(x, y, h)
//      ż = v_z + W_z(x, y, h)
//      Ė = P_avionics + c1·√(v_z² + ε²) + c2·v_z²            [kW = kJ/s]
//
//  The balloon has NO horizontal propulsion: its only lever on the horizontal
//  motion is the altitude, through the sheared wind W(h) (+ optional 3-D features
//  W(x, y, h): vortices / jets, see windParametrization.hpp). The optimiser
//  "surfs" the wind layers and, with 3-D features, also steers through the field.
//
//  √(v_z² + ε²) is a C∞ stand-in for |v_z|: the tape has no kink at v_z = 0, so
//  the exact Hessian is well defined everywhere (ε = eps_vz_mps, 0.05 m/s).
//
//  Written once as a template: T = double gives the collocation residual
//  (DynamicsBlock::eval), T = CppAD::AD<double> gives the tape whose Jacobian
//  and Hessian IPOPT uses (DynJacBalloon). Same function ⇒ derivatives are
//  exact for the residual IPOPT sees.
//
//  To extend (Level 2, more states): change kNz / kNu, the state enum and this
//  function; DynJacBalloon, DynamicsBlock and the output adapt through kNz/kNu
//  (see docs/MASTER_GUIDE.md, Recipe 1).
// ─────────────────────────────────────────────────────────────────────────────
#include <array>
#include <vector>

#include "balloon/models/balloonModel.hpp"
#include "balloon/models/windParametrization.hpp"
#include "balloon/utils/adUtils.hpp"

namespace OB {

inline constexpr int kNz = 4;   // states  [x, y, z, E]
inline constexpr int kNu = 1;   // controls [v_z]

enum BalloonState   { SX = 0, SY = 1, SZ = 2, SE = 3 };
enum BalloonControl { UVZ = 0 };

// Pump + avionics power [kW] for a commanded vertical speed v_z [m/s].
template <class T>
T balloonPower_t(const T& vz, const BalloonModel& b) {
    return T(b.p_avionics_kw) + T(b.c1_pump_kj_per_m) * ad::smoothAbs(vz, b.eps_vz_mps)
         + T(b.c2_pump_kj_s_per_m2) * vz * vz;
}

// Pump-only power [kW] (used by the optional PumpPowerEnvelope).
template <class T>
T pumpPower_t(const T& vz, const BalloonModel& b) {
    return T(b.c1_pump_kj_per_m) * ad::smoothAbs(vz, b.eps_vz_mps) + T(b.c2_pump_kj_s_per_m2) * vz * vz;
}

// f(z, u): time derivative of the state. Z and U are anything indexable with
// operator[] returning T (std::vector<T>, std::array<T,…>, T*).
template <class T, class Z, class U>
std::array<T, kNz> dynBalloon_t(const Z& zk, const U& uk, const BalloonModel& b,
                                const WindProfile& wind) {
    const T h = -zk[SZ];                                           // altitude MSL [m]
    const T x = zk[SX], y = zk[SY];                                // NED north / east [m]
    const std::array<T, 3> W = evalWindField<T>(x, y, h, wind.points(), wind.features(), b.wind_smooth_half_width_m);
    const T vz = uk[UVZ];
    return {
        W[0],                         // ẋ  [m/s]
        W[1],                         // ẏ  [m/s]
        vz + W[2],                    // ż  [m/s]
        balloonPower_t(vz, b),        // Ė  [kW]
    };
}

} // namespace OB
