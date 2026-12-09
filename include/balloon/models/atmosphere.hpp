#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  International Standard Atmosphere (ISA), 0 – 47 km, templated for
//  T = double and T = CppAD::AD<double>.
//
//  OptiFlightC/include/mms/physics.hpp only covers the troposphere (h < 11 km);
//  a stratospheric balloon flies at 15 – 35 km, so the four ISA layers are needed:
//
//    layer            h [m]              T(h) [K]                      P(h)
//    troposphere      0      – 11 000    288.15 − 0.0065 h             P0 (T/T0)^(g/(R·0.0065))
//    tropopause       11 000 – 20 000    216.65                        P11 exp(−g (h−11000)/(R·216.65))
//    strat. lower     20 000 – 32 000    216.65 + 0.001 (h − 20000)    P20 (T/216.65)^(g/(R·L2)),  L2 = −0.001
//    strat. upper     32 000 – 47 000    228.65 + 0.0028 (h − 32000)   P32 (T/228.65)^(g/(R·L3)),  L3 = −0.0028
//
//    ρ(h) = P(h) / (R T(h))
//
//  Lapse-rate sign convention (as in the formula sheet): L = −dT/dh, so the
//  stratospheric layers, where T grows with h, have L < 0 and a NEGATIVE
//  exponent g/(R·L), which makes P decrease with h as it must.
//
//  CppAD safety: each layer formula is evaluated at the altitude CLAMPED to its
//  own interval (so no branch ever takes pow() of a negative number or overflows
//  exp()), and the layer is then selected with ad::condLe. No `if` on h.
//  Outside [0, 47 km] the end layers are extrapolated (troposphere below 0 m,
//  upper stratosphere above 47 km) — both are far from the balloon envelope.
// ─────────────────────────────────────────────────────────────────────────────
#include <cmath>

#include "balloon/utils/adUtils.hpp"

namespace OB::atmosphere {

// Constants: identical to OptiFlightC Physics (g, R, T0, P0, ρ0).
inline constexpr double g    = 9.80665;    // gravitational acceleration [m/s²]
inline constexpr double R    = 287.058;    // specific gas constant of dry air [J/(kg·K)]
inline constexpr double T0   = 288.15;     // sea-level temperature [K]
inline constexpr double P0   = 101325.0;   // sea-level pressure [Pa]
inline constexpr double rho0 = 1.225;      // sea-level density [kg/m³]

// Layer bases and lapse rates (L = −dT/dh).
inline constexpr double H1 = 11000.0, H2 = 20000.0, H3 = 32000.0, H4 = 47000.0;   // [m]
inline constexpr double L0 = 0.0065, L2 = -0.001, L3 = -0.0028;                   // [K/m]
inline constexpr double T11 = 216.65, T20 = 216.65, T32 = 228.65;                 // [K]

// Base pressures, computed once from the formulas (continuity of P at each base).
struct BasePressures {
    double P11, P20, P32;
};
inline const BasePressures& basePressures() {
    static const BasePressures b = [] {
        BasePressures r{};
        r.P11 = P0 * std::pow(T11 / T0, g / (R * L0));
        r.P20 = r.P11 * std::exp(-g * (H2 - H1) / (R * T11));
        r.P32 = r.P20 * std::pow((T20 - L2 * (H3 - H2)) / T20, g / (R * L2));
        return r;
    }();
    return b;
}

// Temperature T(h) [K].
template <class T>
T temperature(const T& h) {
    using ad::clampT; using ad::condLe;
    const T h0 = ad::minT(h, T(H1));
    const T h2 = clampT(h, T(H2), T(H3));
    const T h3 = ad::maxT(h, T(H3));
    const T t0 = T(T0) - T(L0) * h0;
    const T t1 = T(T11);
    const T t2 = T(T20) - T(L2) * (h2 - T(H2));
    const T t3 = T(T32) - T(L3) * (h3 - T(H3));
    return condLe(h, T(H1), t0, condLe(h, T(H2), t1, condLe(h, T(H3), t2, t3)));
}

// Static pressure P(h) [Pa].
template <class T>
T pressure(const T& h) {
    using std::pow; using std::exp;
    using ad::clampT; using ad::condLe;
    const auto& B = basePressures();
    const T h0 = ad::minT(h, T(H1));
    const T h1 = clampT(h, T(H1), T(H2));
    const T h2 = clampT(h, T(H2), T(H3));
    const T h3 = ad::maxT(h, T(H3));
    const T p0 = T(P0)    * pow((T(T0) - T(L0) * h0) / T(T0), T(g / (R * L0)));
    const T p1 = T(B.P11) * exp(-T(g / (R * T11)) * (h1 - T(H1)));
    const T p2 = T(B.P20) * pow((T(T20) - T(L2) * (h2 - T(H2))) / T(T20), T(g / (R * L2)));
    const T p3 = T(B.P32) * pow((T(T32) - T(L3) * (h3 - T(H3))) / T(T32), T(g / (R * L3)));
    return condLe(h, T(H1), p0, condLe(h, T(H2), p1, condLe(h, T(H3), p2, p3)));
}

// Density ρ(h) = P / (R T) [kg/m³].
template <class T>
T density(const T& h) {
    return pressure(h) / (T(R) * temperature(h));
}

// Speed of sound a = √(γ R T) [m/s].
template <class T>
T soundSpeed(const T& h) {
    using std::sqrt;
    return sqrt(T(1.4 * R) * temperature(h));
}

} // namespace OB::atmosphere
