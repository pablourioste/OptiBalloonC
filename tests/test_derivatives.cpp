// ─────────────────────────────────────────────────────────────────────────────
//  Phase-2 gate: exact first and second derivatives of the whole NLP
//
//    * DynJacBalloon tape vs central finite differences of dynBalloon_t<double>
//    * ConstraintSet::checkJacobian  → 0 mismatches   (every block, by name)
//    * LagrangianHessian::check      → 0 mismatches   (cost + every block)
//    * sparse (coloured) CppAD drivers == dense drivers to machine precision
//      (what MMS_SPARSE_AD=1 / MMS_SPARSE_AD=0 select at run time)
//  on small problems (N = 12) of the three scenarios, at x0 and at a perturbed
//  point, so that NFZ, pins, dynamics, pump envelope and penalties are all covered.
// ─────────────────────────────────────────────────────────────────────────────
#include <cmath>
#include <random>
#include <vector>

#include "testHelpers.hpp"
#include "balloon/balloonDirectOCP.hpp"
#include "balloon/models/dynJacBalloon.hpp"
#include "balloon/ocp/SparseTape.hpp"

using namespace OB;

namespace {

constexpr int kN = 12;

// Generic multipliers, same recipe as UC-OP-UF-07's check_hessian.
std::vector<double> genericLambda(size_t m) {
    std::vector<double> lam(m);
    for (size_t i = 0; i < m; ++i) lam[i] = 1.0 + 0.5 * std::sin(1.3 * i);
    return lam;
}

// x0 pushed by a deterministic pseudo-random amount, clipped to the bounds.
std::vector<double> perturbed(const BalloonOCP& ocp, double amp, unsigned seed) {
    std::mt19937 rng(seed);
    std::uniform_real_distribution<double> U(-amp, amp);
    std::vector<double> x = ocp.x0();
    for (size_t i = 0; i < x.size(); ++i) {
        x[i] += U(rng) * std::max(0.05, std::abs(x[i]));
        x[i] = std::clamp(x[i], ocp.lb()[i], ocp.ub()[i]);
    }
    return x;
}

void checkCase(const char* file, std::optional<double> alpha, bool all_soft = false) {
    auto m = obtest::loadMission(file, alpha);
    if (all_soft)   // exercise DomainSoftCost (soft NFZ → avoidance cost + its Hessian)
        for (auto& v : m->in.NFZs) v.strictness = 0.7;
    OcpOptions opt;
    opt.N_override = kN;
    opt.verbose = false;
    BalloonOCP ocp(m->balloon, m->in, m->settings, opt);

    const auto lam = genericLambda(ocp.gl().size());
    for (int p = 0; p < 2; ++p) {
        const std::vector<double> x = p == 0 ? ocp.x0() : perturbed(ocp, 0.02, 7u + p);
        const int jac_bad = ocp.cs().checkJacobian(x, 1e-6, 1e-4, false);
        OB_CHECK(jac_bad == 0);
        const int hes_bad = ocp.lagrangian().check(x, 1.0, lam, 1e-6, 1e-4, false);
        OB_CHECK(hes_bad == 0);
    }
}

} // namespace

// The dynamics tape reproduces dynBalloon_t<double> and its finite differences.
OB_TEST(derivatives, dynamics_tape_vs_fd) {
    auto m = obtest::loadMission("01_wind_shear_basic.json");
    OcpOptions opt;
    opt.N_override = kN;
    opt.verbose = false;
    BalloonOCP ocp(m->balloon, m->in, m->settings, opt);

    const auto& vs = ocp.vs();
    const auto& id = ocp.idx();
    DynJacBalloon dj;
    const std::vector<int> zc{id.x, id.y, id.z, id.E}, uc{id.vz};
    dj.build(m->balloon, m->in.wind, {vs.scale(id.x), vs.scale(id.y), vs.scale(id.z), vs.scale(id.E)},
             {vs.scale(id.vz)}, kN, vs.scale(id.tf), zc, uc, id.tf);
    OB_CHECK(DynJacBalloon::n == 11);
    OB_CHECK(DynJacBalloon::m == 4);

    std::vector<double> xs = perturbed(ocp, 0.05, 3u);
    std::vector<double> jac(DynJacBalloon::m * DynJacBalloon::n, 0.0);
    for (int k = 0; k < kN - 1; ++k) {
        dj.jacobianInto(xs.data(), k, std::nan(""), jac.data());
        std::vector<double> ax(DynJacBalloon::n);
        dj.fillInputs(xs.data(), k, std::nan(""), ax.data());
        auto& tape = dj.tape;
        const auto r0 = tape.Forward(0, ax);
        // residual by hand with T = double (what DynamicsBlock::eval computes)
        const double dt = ax[0] * vs.scale(id.tf) / (kN - 1);
        std::vector<double> zk(4), zk1(4), uk(1), uk1(1);
        for (int i = 0; i < 4; ++i) { zk[i] = ax[1 + i] * vs.scale(zc[i]); zk1[i] = ax[6 + i] * vs.scale(zc[i]); }
        uk[0] = ax[5] * vs.scale(id.vz); uk1[0] = ax[10] * vs.scale(id.vz);
        const auto fk = dynBalloon_t<double>(zk, uk, m->balloon, m->in.wind);
        const auto fk1 = dynBalloon_t<double>(zk1, uk1, m->balloon, m->in.wind);
        for (int i = 0; i < 4; ++i) {
            const double r = (zk1[i] - zk[i] - 0.5 * dt * (fk[i] + fk1[i])) / vs.scale(zc[i]);
            OB_CHECK_NEAR(r0[i], r, 1e-12 * std::max(1.0, std::abs(r)));
        }
        for (int j = 0; j < DynJacBalloon::n; ++j) {
            const double h = 1e-6 * std::max(1.0, std::abs(ax[j]));
            auto ap = ax, am = ax;
            ap[j] += h; am[j] -= h;
            const auto rp = tape.Forward(0, ap), rm = tape.Forward(0, am);
            for (int i = 0; i < 4; ++i) {
                const double fd = (rp[i] - rm[i]) / (2 * h);
                OB_CHECK(std::abs(jac[i * DynJacBalloon::n + j] - fd) <= 1e-6 * std::max(1.0, std::abs(fd)));
            }
        }
    }
}

// Full NLP: Jacobian and Hessian of the Lagrangian against finite differences.
OB_TEST(derivatives, case01_jacobian_hessian)            { checkCase("01_wind_shear_basic.json", 0.0); }
OB_TEST(derivatives, case02_jacobian_hessian_alpha05)    { checkCase("02_pareto_time_energy.json", 0.5); }
OB_TEST(derivatives, case02_jacobian_hessian_alpha1)     { checkCase("02_pareto_time_energy.json", 1.0); }
OB_TEST(derivatives, case03_jacobian_hessian_hard_nfz)   { checkCase("03_nfz_avoidance_3d.json", 0.0); }
OB_TEST(derivatives, case03_jacobian_hessian_soft_nfz)   { checkCase("03_nfz_avoidance_3d.json", 0.3, true); }
// 3-D wind field: ẋ, ẏ, ż depend on x and y too (new Jacobian / Hessian entries of the dynamics tape).
OB_TEST(derivatives, case06_jacobian_hessian_3d_wind)    { checkCase("06_vortex_gyre_3d.json", 0.0); }
OB_TEST(derivatives, case06_jacobian_hessian_3d_wind_a)  { checkCase("06_vortex_gyre_3d.json", 0.6); }

// Sparse coloured drivers (MMS_SPARSE_AD=1, default) == dense drivers (MMS_SPARSE_AD=0).
OB_TEST(derivatives, sparse_equals_dense_drivers) {
    auto m = obtest::loadMission("01_wind_shear_basic.json");
    OcpOptions opt;
    opt.N_override = kN;
    opt.verbose = false;
    BalloonOCP ocp(m->balloon, m->in, m->settings, opt);
    const auto& vs = ocp.vs();
    const auto& id = ocp.idx();
    DynJacBalloon dj;
    dj.build(m->balloon, m->in.wind, {vs.scale(id.x), vs.scale(id.y), vs.scale(id.z), vs.scale(id.E)},
             {vs.scale(id.vz)}, kN, vs.scale(id.tf), {id.x, id.y, id.z, id.E}, {id.vz}, id.tf);
    constexpr int n = DynJacBalloon::n, mo = DynJacBalloon::m;

    ocp::SparseTape sp;
    sp.init(dj.tape, dj.structural_mask, dj.hessianPattern());
    const auto hpat = dj.hessianPattern();
    const std::vector<double> xs = perturbed(ocp, 0.05, 11u);
    const std::vector<double> w{0.3, -1.2, 0.7, 2.1};
    double max_jac = 0.0, max_hes = 0.0;
    for (int k = 0; k < kN - 1; ++k) {
        std::vector<double> ax(n);
        dj.fillInputs(xs.data(), k, std::nan(""), ax.data());
        std::vector<double> js(mo * n, 0.0), hs(n * n, 0.0);
        sp.jacobian(dj.tape, ax.data(), js.data());
        sp.hessian(dj.tape, ax.data(), w.data(), hs.data());
        const auto jd = dj.tape.Jacobian(ax);
        const auto hd = dj.tape.Hessian(ax, w);
        for (int i = 0; i < mo * n; ++i)
            if (dj.structural_mask[i]) max_jac = std::max(max_jac, std::abs(js[i] - jd[i]));
            else OB_CHECK(jd[i] == 0.0);   // structural zeros really are zeros
        for (const auto& [a, b] : hpat) max_hes = std::max(max_hes, std::abs(hs[a * n + b] - hd[a * n + b]));
        // every non-zero of the dense Hessian is inside the pattern
        for (int a = 0; a < n; ++a)
            for (int b = 0; b <= a; ++b) {
                if (hd[a * n + b] == 0.0) continue;
                bool in = false;
                for (const auto& [pa, pb] : hpat) in = in || (pa == a && pb == b);
                OB_CHECK(in);
            }
    }
    std::cout << "    max |sparse − dense|: Jacobian " << max_jac << ", Hessian " << max_hes << "\n";
    OB_CHECK(max_jac <= 1e-13);
    OB_CHECK(max_hes <= 1e-12);
    std::cout << "    MMS_SPARSE_AD in this process: " << (ocp::sparseADEnabled() ? "1 (sparse)" : "0 (dense)") << "\n";
}
