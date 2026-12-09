#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  PointwiseADBlock — per-node algebraic constraints differentiated by CppAD
//
//  Copied from OptiFlightC/include/mms/ocp/PointwiseAD.hpp (namespace MMS → OB).
//
//  Many path constraints are a small function of the variables of ONE node:
//      g_k = F(vars at node k),   k = 0 … N−1
//  (pump power limit, density / pressure envelope, battery reserve, …).
//  The constraint is written ONCE as a templated functor:
//
//      struct MyEnvelope {
//          static constexpr int n_in = 4, n_out = 2;
//          template <class T> void operator()(const T* in, T* out) const;
//      };
//
//  and evaluated with T = double (residuals) and T = CppAD::AD<double>
//  (taped once at construction, re-used for every node). The sparsity pattern
//  is obtained structurally with ForSparseJac (both branches of every
//  CondExp are included), so it never depends on the evaluation point — unlike
//  the numeric "structural_mask" used by the dynamics tapes.
//
//  Rules for functors: inputs are REAL (unscaled) values; no `if` on values —
//  use ad::condGt / ad::maxT so the branch is recorded on the tape.
// ─────────────────────────────────────────────────────────────────────────────
#include <array>
#include "balloon/ocp/SparseTape.hpp"
#include <cmath>
#include <string>
#include <vector>

#include <cppad/cppad.hpp>

#include "balloon/ocp/ConstraintSet.hpp"
#include "balloon/ocp/VarSpace.hpp"
#include "balloon/models/atmosphere.hpp"
#include "balloon/utils/adUtils.hpp"
#include "balloon/models/windParametrization.hpp"

namespace OB::ocp {

// Branch helpers (condGt/condLt/condLe/maxT/…) live in balloon/utils/adUtils.hpp
// (namespace OB::ad) so the physical models can use them too; they are
// re-exported here as ocp::ad together with the two physics helpers below.
namespace ad {
using namespace ::OB::ad;

// ISA density 0–47 km (troposphere + tropopause + stratosphere), CppAD-safe.
// OptiFlightC: troposphere-only Physics formula; OptiBalloonC: atmosphere.hpp.
template <class T>
T rho(const T& altitude) {
    return ::OB::atmosphere::density(altitude);
}

// Smooth C-infinity wind profile — identical to WindProfile::consultateWindAtAltitude
// when max_half_width_m is the profile's halfWidth().
template <class T>
std::array<T, 3> wind(const T& altitude, const std::vector<OB::WindDataPoint>& pts,
                      double max_half_width_m) {
    return OB::evalSmoothWindProfile<T>(altitude, pts, max_half_width_m);
}

// (OptiFlightC's windBody(phi, theta, psi, …) was removed: a balloon has no body attitude.)

} // namespace ad

template <class F>
class PointwiseADBlock : public ConstraintBlock {
public:
    static constexpr int n = F::n_in;
    static constexpr int m = F::n_out;

    // in_cols[j]: base column of input j (node k reads column in_cols[j] + k).
    PointwiseADBlock(std::string name, const VarSpace& vs, int N, std::array<int, n> in_cols,
                     F f, std::array<double, m> lo, std::array<double, m> hi)
        : name_(std::move(name)), vs_(vs), N_(N), cols_(in_cols), f_(std::move(f)), lo_(lo), hi_(hi) {
        using AD = CppAD::AD<double>;
        std::vector<AD> ax(n, AD(1.0)), ay(m);
        CppAD::Independent(ax);
        f_(ax.data(), ay.data());
        tape_.Dependent(ax, ay);
        tape_.optimize();

        std::vector<bool> eye(n * n, false);
        for (int j = 0; j < n; ++j) eye[j * n + j] = true;
        const std::vector<bool> s = tape_.ForSparseJac(n, eye);
        for (int i = 0; i < m; ++i)
            for (int j = 0; j < n; ++j)
                if (s[i * n + j]) pattern_.push_back({i, j});

        // Second-order sparsity of Σ_i w_i·g_i (any w), lower triangle.
        const std::vector<bool> h = tape_.RevSparseHes(n, std::vector<bool>(m, true));
        for (int a = 0; a < n; ++a)
            for (int b = 0; b <= a; ++b)
                if (h[a * n + b] || h[b * n + a]) hpattern_.push_back({a, b});
    }

    std::string name() const override { return name_; }
    int rows() const override { return N_ * m; }

    void bounds(std::vector<double>& g_l, std::vector<double>& g_u) const override {
        for (int k = 0; k < N_; ++k)
            for (int i = 0; i < m; ++i) { g_l.push_back(lo_[i]); g_u.push_back(hi_[i]); }
    }

    void eval(const double* xs, std::vector<double>& g) const override {
        double in[n], out[m];
        for (int k = 0; k < N_; ++k) {
            for (int j = 0; j < n; ++j) in[j] = vs_.real(xs, cols_[j] + k);
            f_(in, out);
            g.insert(g.end(), out, out + m);
        }
    }

    void jacobian(const double* xs, int row0, JacWriter& J) const override {
        std::vector<double> in(n), jac(J.values() ? m * n : 0, 0.0);   // reused per node (Module 2)
        const bool sparse = J.values() && sparseADEnabled();
        if (sparse) initSparse();
        for (int k = 0; k < N_; ++k) {
            if (J.values()) {
                for (int j = 0; j < n; ++j) in[j] = vs_.real(xs, cols_[j] + k);
                // ∂g/∂(real inputs), row-major m × n (sparse: pattern_ entries only)
                if (sparse) sparse_.jacobian(tape_, in.data(), jac.data());
                else        jac = tape_.Jacobian(in);
            }
            for (const auto& [i, j] : pattern_) {
                const int col = cols_[j] + k;
                J.add(row0 + k * m + i, col, J.values() ? jac[i * n + j] * vs_.scale(col) : 0.0);
            }
        }
    }

    void hessian(const double* xs, const double* lambda, HessWriter& H) const override {
        std::vector<double> in(n), hes(H.values() ? n * n : 0, 0.0), w(m);
        const bool sparse = H.values() && sparseADEnabled();
        if (sparse) initSparse();
        for (int k = 0; k < N_; ++k) {
            if (H.values()) {
                for (int j = 0; j < n; ++j) in[j] = vs_.real(xs, cols_[j] + k);
                if (sparse) {
                    sparse_.hessian(tape_, in.data(), lambda + k * m, hes.data());
                } else {
                    w.assign(lambda + k * m, lambda + (k + 1) * m);
                    hes = tape_.Hessian(in, w);
                }
            }
            for (const auto& [a, b] : hpattern_) {
                const int ca = cols_[a] + k, cb = cols_[b] + k;
                H.add(ca, cb, H.values() ? hes[a * n + b] * vs_.scale(ca) * vs_.scale(cb) : 0.0);
            }
        }
    }

private:
    // Sparse drivers (Module 3), built on first use from the structural patterns.
    void initSparse() const {
        if (sparse_.ready()) return;
        std::vector<bool> keep(m * n, false);
        for (const auto& [i, j] : pattern_) keep[i * n + j] = true;
        sparse_.init(tape_, keep, hpattern_);
    }
    mutable SparseTape                sparse_;

    std::string                       name_;
    const VarSpace&                   vs_;
    int                               N_;
    std::array<int, n>                cols_;
    F                                 f_;
    std::array<double, m>             lo_, hi_;
    mutable CppAD::ADFun<double>      tape_;      // Jacobian() is non-const in CppAD
    std::vector<std::pair<int, int>>  pattern_;
    std::vector<std::pair<int, int>>  hpattern_;  // lower triangle of the input Hessian
};

} // namespace OB::ocp
