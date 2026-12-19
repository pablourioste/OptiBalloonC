// ─────────────────────────────────────────────────────────────────────────────
//  Phase-1 gate: ISA atmosphere 0–47 km, C∞ wind profile under CppAD, balloon model
// ─────────────────────────────────────────────────────────────────────────────
#include <cmath>
#include <vector>

#include <cppad/cppad.hpp>

#include "testFramework.hpp"
#include "balloon/io/checkInput.hpp"
#include "balloon/models/atmosphere.hpp"
#include "balloon/models/balloonModel.hpp"
#include "balloon/models/dynamicsBalloon.hpp"
#include "balloon/models/windParametrization.hpp"

using namespace OB;
using ADd = CppAD::AD<double>;

namespace {

double rel(double a, double b) { return std::abs(a - b) / std::max(std::abs(b), 1e-300); }

// Layer profile used by the wind tests (same shape as cases/01).
std::vector<WindDataPoint> layers() {
    return {{15000, {-12, 0, 0}}, {16500, {-12, 0, 0}}, {17500, {0, 18, 0}}, {18500, {0, 18, 0}},
            {19500, {1, 1, 0}},   {20500, {20, 0, 0}},  {21500, {20, 0, 0}}, {22500, {0, 0, 0}},
            {24000, {-10, -10, 0}}};
}

} // namespace

// ISA reference values (U.S. Standard Atmosphere 1976 / ICAO tables).
OB_TEST(models, isa_reference_values) {
    struct Ref { double h, T, P, rho; };
    const Ref refs[] = {
        {0.0,     288.15, 101325.0, 1.2250},
        {11000.0, 216.65, 22632.1,  0.36392},
        {20000.0, 216.65, 5474.89,  0.088035},
        {32000.0, 228.65, 868.019,  0.013225},
        {47000.0, 270.65, 110.906,  0.0014275},
    };
    for (const auto& r : refs) {
        OB_CHECK(rel(atmosphere::temperature(r.h), r.T) < 1e-9);
        OB_CHECK(rel(atmosphere::pressure(r.h), r.P) < 1e-3);
        OB_CHECK(rel(atmosphere::density(r.h), r.rho) < 1e-3);
    }
}

// T, P and ρ are continuous across the four layer bases.
OB_TEST(models, isa_continuity) {
    for (double hb : {11000.0, 20000.0, 32000.0}) {
        const double e = 1e-6;
        OB_CHECK(rel(atmosphere::temperature(hb - e), atmosphere::temperature(hb + e)) < 1e-8);
        OB_CHECK(rel(atmosphere::pressure(hb - e), atmosphere::pressure(hb + e)) < 1e-8);
        OB_CHECK(rel(atmosphere::density(hb - e), atmosphere::density(hb + e)) < 1e-8);
    }
    // Monotone decreasing pressure and density over 0–47 km.
    double P = 1e9, R = 1e9;
    for (double h = 0.0; h <= 47000.0; h += 250.0) {
        OB_CHECK(atmosphere::pressure(h) < P);
        OB_CHECK(atmosphere::density(h) < R);
        P = atmosphere::pressure(h);
        R = atmosphere::density(h);
    }
}

// The AD version records CondExp branches: one tape is valid in EVERY layer.
OB_TEST(models, isa_ad_tape_all_layers) {
    std::vector<ADd> ah(1, ADd(18000.0)), ay(1);
    CppAD::Independent(ah);
    ay[0] = atmosphere::density(ah[0]);
    CppAD::ADFun<double> f(ah, ay);
    for (double h : {500.0, 9000.0, 15000.0, 19999.0, 25000.0, 31000.0, 40000.0, 46000.0}) {
        const std::vector<double> x{h};
        OB_CHECK(rel(f.Forward(0, x)[0], atmosphere::density(h)) < 1e-12);
        const double d_ad = f.Jacobian(x)[0];
        const double eps = 1e-2;
        const double d_fd = (atmosphere::density(h + eps) - atmosphere::density(h - eps)) / (2 * eps);
        OB_CHECK(rel(d_ad, d_fd) < 1e-6);
        OB_CHECK(d_ad < 0.0);
    }
}

// evalSmoothWindProfile<AD>: value = double version, exact 1st/2nd derivatives,
// and the second derivative at a knot is Δm/(2δ) (bounded, no kink).
OB_TEST(models, wind_profile_ad_smooth) {
    WindProfile wp;
    wp.build(layers());
    wp.setHalfWidth(150.0);
    const auto& pts = wp.points();
    OB_CHECK(std::abs(pts.front().altitude_m) < 1e-9);       // ground anchor added
    for (size_t i = 1; i < pts.size(); ++i) OB_CHECK(pts[i].altitude_m > pts[i - 1].altitude_m);

    std::vector<ADd> ah(1, ADd(18000.0)), ay(3);
    CppAD::Independent(ah);
    const auto w = evalSmoothWindProfile<ADd>(ah[0], pts, 150.0);
    for (int i = 0; i < 3; ++i) ay[i] = w[i];
    CppAD::ADFun<double> f(ah, ay);

    for (double h = 16000.0; h <= 25000.0; h += 37.0) {
        const std::vector<double> x{h};
        const auto val = f.Forward(0, x);
        const Vec3 wd = wp.consultateWindAtAltitude(h);
        OB_CHECK_NEAR(val[0], wd.x, 1e-12);
        OB_CHECK_NEAR(val[1], wd.y, 1e-12);
        const auto J = f.Jacobian(x);
        const double e = 1e-3;
        const Vec3 wp1 = wp.consultateWindAtAltitude(h + e), wm1 = wp.consultateWindAtAltitude(h - e);
        OB_CHECK_NEAR(J[0], (wp1.x - wm1.x) / (2 * e), 1e-7);
        OB_CHECK_NEAR(J[1], (wp1.y - wm1.y) / (2 * e), 1e-7);
    }
    // Knot at 17 500 m (east component): slope jumps from +18/1000 to 0 → Δm = −0.018 /m.
    const std::vector<double> xk{17500.0};
    const std::vector<double> H = f.Hessian(xk, std::vector<double>{0.0, 1.0, 0.0});
    const double expected = -0.018 / (2.0 * 150.0);   // Δm / (2δ), other knots ≥ 1 km away
    OB_CHECK(rel(H[0], expected) < 0.05);
    // Hyperbolic tails: a knot at distance d with slope jump Δm shifts the value
    // by ≈ Δm·δ²/(4d). Mid-plateau (d = 500 m, two knots, δ = 150 m) → ≈ 0.3 m/s;
    // with the base optimiser's δ = 5 m the sharp profile is recovered.
    OB_CHECK_NEAR(wp.consultateWindAtAltitude(18000.0).y, 18.0, 0.4);
    OB_CHECK_NEAR(wp.consultateWindAtAltitude(21000.0).x, 20.0, 0.4);
    wp.setHalfWidth(5.0);
    OB_CHECK_NEAR(wp.consultateWindAtAltitude(18000.0).y, 18.0, 1e-3);
    OB_CHECK_NEAR(wp.consultateWindAtAltitude(21000.0).x, 20.0, 1e-3);
}

// Balloon file → model; power formula and dynamics with T = double.
OB_TEST(models, balloon_model_and_dynamics) {
    const BalloonModel b = BalloonModel::load(obtest::repoPath("data/loon_superpressure.json"));
    OB_CHECK(b.name == "loon_superpressure");
    OB_CHECK_NEAR(b.alt_min_m, 16000.0, 0.0);
    OB_CHECK_NEAR(b.alt_max_m, 25000.0, 0.0);
    OB_CHECK_NEAR(b.vz_max_mps, 1.5, 0.0);
    OB_CHECK_NEAR(b.wind_smooth_half_width_m, 150.0, 0.0);

    // P(1 m/s) = 0.05 + 0.8·√(1 + 0.0025) + 0.5·1
    OB_CHECK_NEAR(balloonPower_t(1.0, b), 0.05 + 0.8 * std::sqrt(1.0025) + 0.5, 1e-12);
    // P(0) = P_av + c1·ε  (the C∞ |v_z| never reaches exactly 0)
    OB_CHECK_NEAR(balloonPower_t(0.0, b), 0.05 + 0.8 * 0.05, 1e-12);

    WindProfile wprof;
    wprof.build(layers());
    const std::vector<double> z{100.0, 200.0, -18000.0, 0.0}, u{-1.0};
    const auto f = dynBalloon_t<double>(z, u, b, wprof);
    const auto w = evalSmoothWindProfile<double>(18000.0, wprof.points(), b.wind_smooth_half_width_m);
    OB_CHECK_NEAR(f[SX], w[0], 1e-12);
    OB_CHECK_NEAR(f[SY], w[1], 1e-12);
    OB_CHECK_NEAR(f[SZ], -1.0 + w[2], 1e-12);
    OB_CHECK_NEAR(f[SE], balloonPower_t(-1.0, b), 1e-12);
}

// Reachability check: A→B inside / outside the cone of the reachable winds.
OB_TEST(models, wind_cone_reachability) {
    WindProfile wp;
    wp.build(layers());
    wp.setHalfWidth(150.0);
    OB_CHECK(directionInWindCone(wp, 16000, 25000, 1.0, 1.0));     // NE: between E (18 km) and N (21 km)
    OB_CHECK(directionInWindCone(wp, 16000, 25000, 1.0, 0.0));     // N: a layer blows straight north
    OB_CHECK(!directionInWindCone(wp, 17000, 19000, 1.0, 0.0));    // N: only E and SE winds there
    // Only the east layer available: north-east is NOT reachable.
    OB_CHECK(!directionInWindCone(wp, 17600, 18400, 1.0, 1.0));
}

// ── 3-D wind field: vortex + gaussian features on top of the 1-D profile ──────────────────────
namespace {
WindProfile windWithFeatures() {
    WindProfile wp;
    wp.build(layers());
    wp.setHalfWidth(150.0);
    WindFeature v;                          // ccw gyre: R = 30 km, V = 25 m/s, centre (0 N, 40 km E), 21 km
    v.kind = WindFeature::Kind::Vortex;
    v.xc = 0.0; v.yc = 40000.0; v.h0 = 21000.0; v.sigma_h = 1200.0; v.radius_m = 30000.0; v.peak_mps = 25.0; v.sense = +1;
    WindFeature g;                          // jet core: 12 m/s towards the east, σ = 15 km, at 19 km
    g.kind = WindFeature::Kind::Gaussian;
    g.xc = 20000.0; g.yc = 10000.0; g.h0 = 19000.0; g.sigma_h = 800.0; g.sigma_xy_m = 15000.0; g.amp = {0.0, 12.0, 0.5};
    wp.setFeatures({v, g});
    return wp;
}
} // namespace

// Physical shape of the features: peak at r = R, zero at the centre, sense of rotation, envelopes.
OB_TEST(models, wind_features_shape) {
    WindProfile wp;                         // background removed to read the feature alone
    wp.build({{15000, {0, 0, 0}}, {25000, {0, 0, 0}}});
    WindFeature v;
    v.kind = WindFeature::Kind::Vortex;
    v.xc = 1000.0; v.yc = -2000.0; v.h0 = 20000.0; v.sigma_h = 1000.0; v.radius_m = 20000.0; v.peak_mps = 30.0; v.sense = +1;
    wp.setFeatures({v});
    OB_CHECK(wp.hasFeatures());

    const Vec3 c = wp.at(v.xc, v.yc, v.h0);                         // eye of the vortex: calm
    OB_CHECK_NEAR(std::hypot(c.x, c.y), 0.0, 1e-9);
    const Vec3 e = wp.at(v.xc, v.yc + v.radius_m, v.h0);            // east flank, ccw → blows north, |W| = V
    OB_CHECK_NEAR(e.x, 30.0, 1e-9);
    OB_CHECK_NEAR(e.y, 0.0, 1e-9);
    const Vec3 s = wp.at(v.xc - v.radius_m, v.yc, v.h0);            // south flank, ccw → blows east
    OB_CHECK_NEAR(s.y, 30.0, 1e-9);
    OB_CHECK_NEAR(s.x, 0.0, 1e-9);
    for (double r : {5000.0, 12000.0, 28000.0, 45000.0})            // |W| ≤ V everywhere (peak at R)
        OB_CHECK(std::hypot(wp.at(v.xc, v.yc + r, v.h0).x, wp.at(v.xc, v.yc + r, v.h0).y) <= 30.0 + 1e-9);
    OB_CHECK_NEAR(wp.at(v.xc, v.yc + v.radius_m, v.h0 + 1000.0).x, 30.0 * std::exp(-0.5), 1e-9);   // g(1σ)
    v.sense = -1;
    wp.setFeatures({v});
    OB_CHECK_NEAR(wp.at(v.xc, v.yc + v.radius_m, v.h0).x, -30.0, 1e-9);                            // cw
    wp.clearFeatures();
    OB_CHECK(!wp.hasFeatures());
    OB_CHECK_NEAR(wp.at(v.xc, v.yc + v.radius_m, v.h0).x, 0.0, 1e-12);
}

// evalWindField<AD> == double; exact Jacobian / Hessian in (x, y, h); no features ⇒ the old 1-D profile.
OB_TEST(models, wind_field_ad_exact) {
    const WindProfile wp = windWithFeatures();
    std::vector<ADd> ax(3), ay(3);
    ax[0] = 5000.0; ax[1] = 30000.0; ax[2] = 20000.0;
    CppAD::Independent(ax);
    const auto w = evalWindField<ADd>(ax[0], ax[1], ax[2], wp.points(), wp.features(), 150.0);
    for (int i = 0; i < 3; ++i) ay[i] = w[i];
    CppAD::ADFun<double> f(ax, ay);

    const double pts[][3] = {{5000, 30000, 20000}, {-8000, 52000, 21200}, {20000, 12000, 19000}, {0, 40000, 21000},
                             {35000, 5000, 18500}};
    for (const auto& p : pts) {
        const std::vector<double> x{p[0], p[1], p[2]};
        const auto val = f.Forward(0, x);
        const Vec3 wd = wp.at(p[0], p[1], p[2]);
        OB_CHECK_NEAR(val[0], wd.x, 1e-11);
        OB_CHECK_NEAR(val[1], wd.y, 1e-11);
        OB_CHECK_NEAR(val[2], wd.z, 1e-11);
        const auto J = f.Jacobian(x);          // 3×3 row-major: dW_i / dx_j
        for (int j = 0; j < 3; ++j) {
            const double e = j < 2 ? 1.0 : 1e-2;
            auto xp = x, xm = x;
            xp[j] += e; xm[j] -= e;
            const Vec3 a = wp.at(xp[0], xp[1], xp[2]), b = wp.at(xm[0], xm[1], xm[2]);
            OB_CHECK_NEAR(J[0 * 3 + j], (a.x - b.x) / (2 * e), 1e-6);
            OB_CHECK_NEAR(J[1 * 3 + j], (a.y - b.y) / (2 * e), 1e-6);
            OB_CHECK_NEAR(J[2 * 3 + j], (a.z - b.z) / (2 * e), 1e-6);
        }
        // Hessian of W_E against finite differences of the AD Jacobian
        const auto H = f.Hessian(x, std::vector<double>{0.0, 1.0, 0.0});
        for (int j = 0; j < 3; ++j) {
            const double e = j < 2 ? 1.0 : 1e-2;
            auto xp = x, xm = x;
            xp[j] += e; xm[j] -= e;
            const auto Jp = f.Jacobian(xp), Jm = f.Jacobian(xm);
            for (int i = 0; i < 3; ++i)
                OB_CHECK_NEAR(H[i * 3 + j], (Jp[1 * 3 + i] - Jm[1 * 3 + i]) / (2 * e), 1e-7);
        }
    }
    // with the features removed the field is the 1-D profile (any position)
    WindProfile bare = wp;
    bare.clearFeatures();
    const Vec3 a = bare.at(1e4, -3e4, 18000.0), b = bare.consultateWindAtAltitude(18000.0);
    OB_CHECK_NEAR(a.x, b.x, 1e-12);
    OB_CHECK_NEAR(a.y, b.y, 1e-12);
}
