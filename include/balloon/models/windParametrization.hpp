#ifndef WINDPARAMETRIZATION_HPP
#define WINDPARAMETRIZATION_HPP

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>
#include "balloon/utils/mathUtils.hpp"   // Vec3

// Copied from OptiFlightC/include/mms/windParametrization.hpp (namespace MMS → OB).
// Changes: WindProfile carries the smoothing half-width (see setHalfWidth) and the optional 3-D features.

namespace OB {

// One user-supplied wind sample: a wind vector measured at a single ABSOLUTE
// altitude. Altitudes are metres above mean sea level (MSL), positive up — the
// same convention the solver uses for -z (see geodeticToNed / DEMGrid, where the
// vertical state is absolute MSL, not relative to the mission reference).
struct WindDataPoint {
    double altitude_m;   // absolute altitude [m MSL], positive up
    Vec3   wind_speed;   // (Wx, Wy, Wz) NED [m/s]
};

// C-infinity hyperbolic-smoothed piecewise-linear wind profile evaluation.
// Exact identity for piecewise-linear functions with constant-hold outside
// [a_0, a_{M-1}]:
//   w(h) = w_0 + sum_{k=0}^{M-1} (m_k - m_{k-1}) * ramp_delta(h - a_k),
// where ramp_delta(x) = 0.5 * (x + sqrt(x^2 + delta^2)), m_{-1} = m_{M-1} = 0.
// Eliminates C^0 kinks at layer breakpoints so IPOPT's exact-Hessian Newton
// steps never 2-cycle across an altitude layer boundary, while matching the
// sharp piecewise-linear profile to ~1-2 cm/s at knots and <2 mm/s away from
// knots. Works identically for T = double and T = CppAD::AD<double>.
template <typename T>
std::array<T, 3> evalSmoothWindProfile(const T& altitude,
                                       const std::vector<WindDataPoint>& pts,
                                       double max_half_width_m = 5.0)
{
    using std::sqrt;
    const size_t M = pts.size();
    if (M == 0) return {T(0.0), T(0.0), T(0.0)};
    T wx = T(pts[0].wind_speed.x);
    T wy = T(pts[0].wind_speed.y);
    T wz = T(pts[0].wind_speed.z);
    if (M == 1) return {wx, wy, wz};

    // Segment slopes m_i on [pts[i], pts[i+1]]
    std::vector<Vec3> m(M - 1, Vec3{0.0, 0.0, 0.0});
    for (size_t i = 0; i + 1 < M; ++i) {
        const double span = pts[i + 1].altitude_m - pts[i].altitude_m;
        if (span > 1e-6) {
            m[i].x = (pts[i + 1].wind_speed.x - pts[i].wind_speed.x) / span;
            m[i].y = (pts[i + 1].wind_speed.y - pts[i].wind_speed.y) / span;
            m[i].z = (pts[i + 1].wind_speed.z - pts[i].wind_speed.z) / span;
        }
    }

    for (size_t k = 0; k < M; ++k) {
        const Vec3 m_prev = (k > 0)     ? m[k - 1] : Vec3{0.0, 0.0, 0.0};
        const Vec3 m_next = (k + 1 < M) ? m[k]     : Vec3{0.0, 0.0, 0.0};
        const double dmx = m_next.x - m_prev.x;
        const double dmy = m_next.y - m_prev.y;
        const double dmz = m_next.z - m_prev.z;
        if (std::abs(dmx) <= 1e-15 && std::abs(dmy) <= 1e-15 && std::abs(dmz) <= 1e-15)
            continue;

        double min_span = 1e9;
        if (k > 0)     min_span = std::min(min_span, pts[k].altitude_m - pts[k - 1].altitude_m);
        if (k + 1 < M) min_span = std::min(min_span, pts[k + 1].altitude_m - pts[k].altitude_m);
        const double delta  = std::max(1e-3, std::min(max_half_width_m, 0.15 * min_span));
        const double delta2 = delta * delta;

        const T dx   = altitude - T(pts[k].altitude_m);
        const T ramp = T(0.5) * (dx + sqrt(dx * dx + T(delta2)));
        wx += T(dmx) * ramp;
        wy += T(dmy) * ramp;
        wz += T(dmz) * ramp;
    }
    return {wx, wy, wz};
}

// ─────────────────────────────────────────────────────────────────────────────
//  3-D wind field (OptiBalloonC extension):   W(x, y, h) = W_profile(h) + Σ_k F_k(x, y, h)
//
//  The 1-D profile is the "background" (stratified atmosphere). Each WindFeature is a
//  localised, C∞ perturbation with a Gaussian altitude envelope g(h) = exp(−(h−h0)²/2σ_h²):
//
//    vortex    cyclone / gyre of radius R and peak tangential speed V (at r = R):
//                  W_θ(r) = V·(r/R)·exp(½(1 − r²/R²))      (Gaussian vortex, no singularity)
//              written without r or atan2 so it is smooth everywhere (also at the centre):
//                  W_N =  s·(V/R)·e^{½(1−r²/R²)}·g(h)·(y − y_c)
//                  W_E = −s·(V/R)·e^{½(1−r²/R²)}·g(h)·(x − x_c)      s = +1 ccw (seen from above), −1 cw
//    gaussian  jet core / wind patch: amp·exp(−r²/2σ_xy²)·g(h), amp = (W_N, W_E, W_D)
//
//  Everything is built from + − × exp only, so it runs unchanged for T = double and
//  T = CppAD::AD<double> and the Jacobian / exact Hessian of the dynamics stay exact.
//  x, y are the NED (north, east) coordinates of the state, h = −z the MSL altitude.
// ─────────────────────────────────────────────────────────────────────────────
struct WindFeature {
    enum class Kind { Vortex, Gaussian };
    Kind   kind = Kind::Vortex;
    double lat = 0, lon = 0;        // centre, geodetic (input file)
    double xc = 0, yc = 0;          // centre, NED [m] (filled by transformInputDataToNed)
    double h0 = 20000.0;            // altitude of the layer centre [m MSL]
    double sigma_h = 1000.0;        // vertical half-thickness σ_h of the Gaussian envelope [m]
    // vortex
    double radius_m = 20000.0;      // radius of maximum wind R [m]
    double peak_mps = 0.0;          // peak tangential speed V [m/s]
    int    sense    = +1;           // +1 counter-clockwise, −1 clockwise (seen from above, N up / E right)
    // gaussian
    double sigma_xy_m = 20000.0;    // horizontal σ [m]
    Vec3   amp{0.0, 0.0, 0.0};      // peak vector (W_N, W_E, W_D) [m/s]
};

template <typename T>
std::array<T, 3> evalWindFeatures(const T& x, const T& y, const T& h, const std::vector<WindFeature>& fs)
{
    using std::exp;
    T wn = T(0.0), we = T(0.0), wd = T(0.0);
    for (const auto& f : fs) {
        const T dh = h - T(f.h0);
        const T g  = exp(T(-0.5 / (f.sigma_h * f.sigma_h)) * dh * dh);
        const T dn = x - T(f.xc), de = y - T(f.yc);
        const T r2 = dn * dn + de * de;
        if (f.kind == WindFeature::Kind::Vortex) {
            const T k = T(f.sense * f.peak_mps / f.radius_m) * exp(T(0.5) * (T(1.0) - r2 / T(f.radius_m * f.radius_m))) * g;
            wn += k * de;
            we -= k * dn;
        } else {
            const T q = exp(T(-0.5 / (f.sigma_xy_m * f.sigma_xy_m)) * r2) * g;
            wn += T(f.amp.x) * q;
            we += T(f.amp.y) * q;
            wd += T(f.amp.z) * q;
        }
    }
    return {wn, we, wd};
}

// Full field: smoothed 1-D profile + features. With no features it is exactly evalSmoothWindProfile(h).
template <typename T>
std::array<T, 3> evalWindField(const T& x, const T& y, const T& h, const std::vector<WindDataPoint>& pts,
                               const std::vector<WindFeature>& fs, double max_half_width_m)
{
    std::array<T, 3> w = evalSmoothWindProfile<T>(h, pts, max_half_width_m);
    if (!fs.empty()) {
        const auto f = evalWindFeatures<T>(x, y, h, fs);
        w[0] += f[0]; w[1] += f[1]; w[2] += f[2];
    }
    return w;
}

// Piecewise-linear wind profile built from an unordered set of WindDataPoints.
//
// The user inserts as many (altitude, wind) samples as desired, in any order.
// build() sorts them ascending by altitude and — unless the user provides a
// sample at ground level (≈ 0 m MSL, which overrides it) — anchors the ground
// at zero wind (0 m MSL -> {0,0,0}). consultateWindAtAltitude() then returns the
// linear interpolation of the wind between the two bracketing samples; below the
// lowest / above the highest sample the nearest value is held constant.
//
// Example: samples {500 m -> [10,0,0], 1000 m -> [20,0,0]} with the default
// ground anchor yield, in NED x: 0 at 0 m, ramping linearly to 10 at 500 m, to
// 20 at 1000 m, and held at 20 above 1000 m.
class WindProfile {
public:
    // Build (or rebuild) the profile from raw samples.
    //  - raw_points       : samples in any order; copied, sorted, de-duplicated.
    //  - add_ground_anchor : when true (default) and no sample sits at ≈ 0 m MSL,
    //                        insert the (0 m -> {0,0,0}) ground anchor.
    void build(std::vector<WindDataPoint> raw_points, bool add_ground_anchor = true);

    // Wind at an ABSOLUTE MSL altitude [m, positive up] — i.e. exactly the value
    // every call site already computes as -z. Linear interpolation between the
    // bracketing samples; constant-hold outside the sampled range. An empty
    // profile returns {0,0,0}.
    Vec3 consultateWindAtAltitude(double altitude_msl_m) const;

    const std::vector<WindDataPoint>& points() const { return points_; }

    // ── 3-D extension: localised features on top of the profile (see WindFeature) ──
    // consultateWindAtAltitude(h) is the BACKGROUND profile only; at(x, y, h) adds the features.
    void setFeatures(std::vector<WindFeature> f) { features_ = std::move(f); }
    void clearFeatures() { features_.clear(); }
    const std::vector<WindFeature>& features() const { return features_; }
    std::vector<WindFeature>&       mutableFeatures() { return features_; }
    bool hasFeatures() const { return !features_.empty(); }
    // Wind at the NED position (x north, y east) and absolute altitude h [m MSL].
    Vec3 at(double x, double y, double h) const {
        const auto w = evalWindField<double>(x, y, h, points_, features_, half_width_m_);
        return Vec3{w[0], w[1], w[2]};
    }
    bool        empty() const { return points_.empty(); }
    std::size_t size()  const { return points_.size();  }

    // OptiBalloonC: half-width δ [m] of the hyperbolic smoothing at each knot
    // (max_half_width_m of evalSmoothWindProfile). OptiFlightC hard-codes 5 m;
    // stratospheric layers are kilometres thick, so the balloon model sets it
    // (wind_smooth_half_width_m, default 150 m). The SAME value must be used by
    // the double evaluation (here) and by the CppAD tapes (DynJacBalloon).
    void   setHalfWidth(double delta_m) { half_width_m_ = delta_m > 1e-3 ? delta_m : 1e-3; }
    double halfWidth() const { return half_width_m_; }

private:
    std::vector<WindDataPoint> points_;   // sorted ascending by altitude (MSL)
    std::vector<WindFeature>   features_; // optional 3-D perturbations (empty → pure 1-D wind)
    double half_width_m_ = 150.0;
};

} // namespace OB

#endif // WINDPARAMETRIZATION_HPP
