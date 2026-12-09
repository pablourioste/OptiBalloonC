#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  DynJacBalloon — CppAD tape of ONE trapezoidal collocation step
//
//  Structural twin of OptiFlightC/include/mms/dynJacUF07.hpp (DynJacCppAD):
//
//      inputs  (n = 1 + 2(nz + nu) = 11, SCALED):  [tf | z_k(4) | u_k(1) | z_k+1(4) | u_k+1(1)]
//      outputs (m = nz = 4):  r = ( z_k+1 − z_k − Δt/2·(f(z_k,u_k) + f(z_k+1,u_k+1)) ) / r_scale
//      Δt = tf·S_tf / (N − 1)        (multi-phase: DynamicsBlock feeds tf_p·(N−1)/steps_p)
//
//  The tape is recorded once (build) and reused for every step k = 0 … N−2:
//    * jacobianPattern()  — structural Jacobian sparsity (ForSparseJac, x-independent)
//    * hessianPattern()   — lower-triangle pairs of ∇²(Σ wᵢ rᵢ) (RevSparseHes)
//    * jacobianInto / hessianInto — values through StepTapeDerivs → SparseTape
//      (coloured sparse drivers; MMS_SPARSE_AD=0 → dense legacy drivers)
//  Everything above is fed directly to DynamicsBlock (Jacobian) and, through
//  DynamicsBlock::hessian, to LagrangianHessian.
//
//  Differences with dynJacUF07: the column layout is given as vectors (no DynIdx
//  struct) and nz / nu come from dynamicsBalloon.hpp, so adding a state only
//  changes kNz / kNu and dynBalloon_t.
// ─────────────────────────────────────────────────────────────────────────────
#include <cmath>
#include <utility>
#include <vector>

#include <cppad/cppad.hpp>

#include "balloon/models/dynamicsBalloon.hpp"
#include "balloon/ocp/SparseTape.hpp"

namespace OB {

struct DynJacBalloon {
    static constexpr int nz = kNz;
    static constexpr int nu = kNu;
    static constexpr int n  = 1 + 2 * (nz + nu);   // tape inputs
    static constexpr int m  = nz;                   // tape outputs (defects)

    CppAD::ADFun<double> tape;
    std::vector<bool>    structural_mask;           // m×n row-major
    std::vector<int>     z_cols, u_cols;            // first column of each state / control block
    int                  tf_col = -1;               // used when the caller passes tf_in = NaN

    // z_scale / u_scale: VarSpace scales of the state / control blocks (residuals
    // are divided by z_scale, as DynamicsBlock::eval does). tf_scale: scale of tf.
    void build(const BalloonModel& balloon, const std::vector<WindDataPoint>& wind_pts,
               const std::vector<double>& z_scale, const std::vector<double>& u_scale,
               int N_nodes, double tf_scale,
               std::vector<int> z_columns, std::vector<int> u_columns, int tf_column) {
        z_cols = std::move(z_columns);
        u_cols = std::move(u_columns);
        tf_col = tf_column;

        using ADd = CppAD::AD<double>;
        // Recording point: generic, asymmetric values (the sparsity patterns are
        // structural, so the point only has to be inside the domain of every op).
        std::vector<ADd> ax(n);
        ax[0] = 1.0;
        for (int i = 0; i < nz; ++i) ax[1 + i]           = 0.3 + 0.11 * i;
        for (int i = 0; i < nu; ++i) ax[1 + nz + i]      = 0.21 + 0.07 * i;
        for (int i = 0; i < nz; ++i) ax[1 + nz + nu + i] = 0.35 + 0.13 * i;
        for (int i = 0; i < nu; ++i) ax[1 + 2 * nz + nu + i] = -0.17 + 0.05 * i;
        ax[1 + SZ]           = -18.0;   // z ≈ −18 km in units of a 1 km scale: any value works
        ax[1 + nz + nu + SZ] = -18.2;

        CppAD::Independent(ax);

        const ADd tf_real = ax[0] * ADd(tf_scale);
        std::vector<ADd> zk(nz), zk1(nz), uk(nu), uk1(nu);
        for (int i = 0; i < nz; ++i) { zk[i] = ax[1 + i] * z_scale[i];  zk1[i] = ax[1 + nz + nu + i] * z_scale[i]; }
        for (int i = 0; i < nu; ++i) { uk[i] = ax[1 + nz + i] * u_scale[i]; uk1[i] = ax[1 + 2 * nz + nu + i] * u_scale[i]; }

        const ADd dt  = tf_real / ADd(N_nodes - 1);
        const auto fk  = dynBalloon_t<ADd>(zk,  uk,  balloon, wind_pts);
        const auto fk1 = dynBalloon_t<ADd>(zk1, uk1, balloon, wind_pts);

        std::vector<ADd> ay(m);
        for (int i = 0; i < nz; ++i)
            ay[i] = (zk1[i] - zk[i] - (dt / ADd(2.0)) * (fk[i] + fk1[i])) / ADd(z_scale[i]);

        CppAD::ADFun<double> f(ax, ay);
        f.optimize();
        tape = std::move(f);

        std::vector<bool> eye(n * n, false);
        for (int j = 0; j < n; ++j) eye[j * n + j] = true;
        structural_mask = tape.ForSparseJac(n, eye);
    }

    // (row, tape column) pairs of the structural Jacobian.
    std::vector<std::pair<int, int>> jacobianPattern() const {
        std::vector<std::pair<int, int>> pat;
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < n; ++j)
                if (structural_mask[i * n + j]) pat.push_back({i, j});
        return pat;
    }

    // Lower-triangle pairs (a ≥ b) of tape inputs where Σ_i w_i·r_i may have a
    // non-zero second derivative (independent of x and w).
    std::vector<std::pair<int, int>> hessianPattern() const {
        auto& t = const_cast<CppAD::ADFun<double>&>(tape);
        std::vector<bool> eye(n * n, false);
        for (int j = 0; j < n; ++j) eye[j * n + j] = true;
        t.ForSparseJac(n, eye);
        const std::vector<bool> h = t.RevSparseHes(n, std::vector<bool>(m, true));
        std::vector<std::pair<int, int>> pat;
        for (int a = 0; a < n; ++a)
            for (int b = 0; b <= a; ++b)
                if (h[a * n + b] || h[b * n + a]) pat.push_back({a, b});
        return pat;
    }

    // Tape inputs of step k: [tf | z_k | u_k | z_k+1 | u_k+1] (scaled).
    void fillInputs(const double* xs, int k, double tf_in, double* ax) const {
        ax[0] = std::isnan(tf_in) ? xs[tf_col] : tf_in;
        for (int i = 0; i < nz; ++i) ax[1 + i]               = xs[z_cols[i] + k];
        for (int i = 0; i < nu; ++i) ax[1 + nz + i]          = xs[u_cols[i] + k];
        for (int i = 0; i < nz; ++i) ax[1 + nz + nu + i]     = xs[z_cols[i] + k + 1];
        for (int i = 0; i < nu; ++i) ax[1 + 2 * nz + nu + i] = xs[u_cols[i] + k + 1];
    }

    // In-place derivatives of step k (no allocation per step; sparse drivers).
    // jac: m×n, hes: n×n row-major; only structural / pattern entries are written.
    mutable ocp::StepTapeDerivs derivs_;

    void jacobianInto(const double* xs, int k, double tf_in, double* jac) const {
        derivs_.ax.resize(n);
        fillInputs(xs, k, tf_in, derivs_.ax.data());
        derivs_.jacobian(const_cast<CppAD::ADFun<double>&>(tape), structural_mask,
                         [this] { return hessianPattern(); }, jac);
    }

    void hessianInto(const double* xs, int k, double tf_in, const double* w, double* hes) const {
        derivs_.ax.resize(n);
        fillInputs(xs, k, tf_in, derivs_.ax.data());
        derivs_.hessian(const_cast<CppAD::ADFun<double>&>(tape), structural_mask,
                        [this] { return hessianPattern(); }, w, hes);
    }
};

} // namespace OB
