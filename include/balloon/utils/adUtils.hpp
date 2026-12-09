#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  adUtils — branch helpers usable with both double and CppAD::AD<double>
//
//  Moved out of OptiFlightC/include/mms/ocp/PointwiseAD.hpp (namespace ad) so
//  that the physical models (atmosphere.hpp, dynamicsBalloon.hpp) can use them
//  without depending on the OCP layer. PointwiseAD.hpp re-exports them as
//  OB::ocp::ad, so functors written for OptiFlightC compile unchanged.
//
//  THE RULE of every CppAD-taped function in this repository:
//      never write `if (x > y)` on a value that depends on the variables —
//      the tape records ONE branch, chosen at build time, forever.
//  Use condGt / condLt / condLe (→ CppAD::CondExp*), which record both branches.
// ─────────────────────────────────────────────────────────────────────────────
#include <cmath>
#include <cppad/cppad.hpp>

namespace OB::ad {

inline double condGt(double a, double b, double t, double f) { return a > b ? t : f; }
inline double condLt(double a, double b, double t, double f) { return a < b ? t : f; }
inline double condLe(double a, double b, double t, double f) { return a <= b ? t : f; }

template <class B> CppAD::AD<B> condGt(const CppAD::AD<B>& a, const CppAD::AD<B>& b,
                                       const CppAD::AD<B>& t, const CppAD::AD<B>& f) { return CppAD::CondExpGt(a, b, t, f); }
template <class B> CppAD::AD<B> condLt(const CppAD::AD<B>& a, const CppAD::AD<B>& b,
                                       const CppAD::AD<B>& t, const CppAD::AD<B>& f) { return CppAD::CondExpLt(a, b, t, f); }
template <class B> CppAD::AD<B> condLe(const CppAD::AD<B>& a, const CppAD::AD<B>& b,
                                       const CppAD::AD<B>& t, const CppAD::AD<B>& f) { return CppAD::CondExpLe(a, b, t, f); }

template <class T> T maxT(const T& a, const T& b) { return condGt(a, b, a, b); }
template <class T> T minT(const T& a, const T& b) { return condLt(a, b, a, b); }
template <class T> T clampT(const T& v, const T& lo, const T& hi) { return minT(maxT(v, lo), hi); }

// C∞ approximation of |v|:  √(v² + ε²).  Exact derivative everywhere, error ≤ ε.
template <class T> T smoothAbs(const T& v, double eps) {
    using std::sqrt;
    return sqrt(v * v + T(eps * eps));
}

} // namespace OB::ad
