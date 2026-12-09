#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  SparseTape — sparse first and second derivatives of a CppAD tape
//
//  ADFun::Jacobian / ADFun::Hessian compute the FULL dense matrix: one sweep per
//  input (Hessian: n forward-1 + reverse-2 sweeps). The derivative tapes of this
//  project are sparse (a collocation step couples node k and node k+1 only through
//  tf, so the Hessian is block-diagonal), and CppAD's sparse drivers colour the
//  columns so that several are obtained from ONE sweep.
//
//  Usage (one object per tape, built once):
//      SparseTape sd;
//      sd.init(tape, jac_keep, hess_lower_pairs);
//      sd.jacobian(tape, x, jac);      // writes only jac_keep entries of the m×n row-major jac
//      sd.hessian (tape, x, w, hes);   // writes only the listed (a ≥ b) entries hes[a·n + b]
//
//  Entries that are not requested are never written: the caller zero-initialises
//  its buffers once and keeps reusing them (no allocation per call).
//
//  Runtime switch: MMS_SPARSE_AD=0 → the legacy dense drivers (bit-identical to
//  the code before this module), anything else / unset → sparse drivers.
//
//  Not thread-safe: the work objects cache the colouring and are mutated on use.
// ─────────────────────────────────────────────────────────────────────────────
#include <cppad/cppad.hpp>

#include <algorithm>
#include <cstdlib>
#include <string>
#include <utility>
#include <vector>

namespace OB::ocp {

inline bool sparseADEnabled() {
    static const bool on = [] {
        const char* e = std::getenv("MMS_SPARSE_AD");
        return !(e && std::string(e) == "0");
    }();
    return on;
}

class SparseTape {
public:
    using SizeVec = std::vector<size_t>;
    using DblVec  = std::vector<double>;

    // jac_keep: m·n row-major flags of the Jacobian entries to compute (an entry
    //           CppAD proves structurally zero is dropped: it is always 0).
    // hess_lower: (a, b) input pairs of the Hessian of Σ w_i y_i that may be non-zero
    //           (stored as row = max, col = min). MUST cover every non-zero.
    void init(CppAD::ADFun<double>& tape, const std::vector<bool>& jac_keep,
              const std::vector<std::pair<int, int>>& hess_lower) {
        n_ = tape.Domain();
        m_ = tape.Range();
        x_.assign(n_, 0.0);
        w_.assign(m_, 0.0);

        // ── Jacobian: structural pattern (forward, identity seed) ────────────
        CppAD::sparse_rc<SizeVec> eye(n_, n_, n_);
        for (size_t j = 0; j < n_; ++j) eye.set(j, j, j);
        tape.for_jac_sparsity(eye, false, false, true, jpat_);
        std::vector<bool> structural(m_ * n_, false);
        for (size_t k = 0; k < jpat_.nnz(); ++k) structural[jpat_.row()[k] * n_ + jpat_.col()[k]] = true;

        std::vector<std::pair<size_t, size_t>> jsel;
        for (size_t i = 0; i < m_; ++i)
            for (size_t j = 0; j < n_; ++j)
                if (jac_keep[i * n_ + j] && structural[i * n_ + j]) jsel.push_back({i, j});
        CppAD::sparse_rc<SizeVec> jsub(m_, n_, jsel.size());
        for (size_t k = 0; k < jsel.size(); ++k) jsub.set(k, jsel[k].first, jsel[k].second);
        jsub_ = CppAD::sparse_rcv<SizeVec, DblVec>(jsub);
        jidx_.resize(jsel.size());
        for (size_t k = 0; k < jsel.size(); ++k) jidx_[k] = jsel[k].first * n_ + jsel[k].second;

        // ── Hessian pattern: the caller's pairs (from ForSparseJac + RevSparseHes,
        // as every tape here computes them), symmetrised. NOT for_hes_sparsity:
        // with CppAD 20240000 it misses true non-zeros of these tapes (e.g. the
        // (z, tf) coupling through ρ(z)), and a pattern that is too small makes the
        // colouring merge interacting columns → wrong values (checked in
        // OptiFlightC/tests/ad_microbench.cpp: sparse == dense to round-off).
        std::vector<std::pair<size_t, size_t>> hsel;
        std::vector<bool> seen(n_ * n_, false);
        for (const auto& [a, b] : hess_lower) {
            const size_t r = static_cast<size_t>(std::max(a, b)), c = static_cast<size_t>(std::min(a, b));
            if (seen[r * n_ + c]) continue;
            seen[r * n_ + c] = true;
            hsel.push_back({r, c});
        }
        std::vector<std::pair<size_t, size_t>> sym;
        for (const auto& [r, c] : hsel) {
            sym.push_back({r, c});
            if (r != c) sym.push_back({c, r});
        }
        hpat_ = CppAD::sparse_rc<SizeVec>(n_, n_, sym.size());
        for (size_t k = 0; k < sym.size(); ++k) hpat_.set(k, sym[k].first, sym[k].second);

        CppAD::sparse_rc<SizeVec> hsub(n_, n_, hsel.size());
        for (size_t k = 0; k < hsel.size(); ++k) hsub.set(k, hsel[k].first, hsel[k].second);
        hsub_ = CppAD::sparse_rcv<SizeVec, DblVec>(hsub);
        hidx_.resize(hsel.size());
        for (size_t k = 0; k < hsel.size(); ++k) hidx_[k] = hsel[k].first * n_ + hsel[k].second;

        jwork_.clear();
        hwork_.clear();
        ready_ = true;
    }

    bool ready() const { return ready_; }
    size_t jacColors() const { return jac_colors_; }
    size_t hesColors() const { return hes_colors_; }

    // Forward mode with every colour of columns in ONE vector sweep (group_max =
    // n). Reverse mode needs fewer colours (≈ m) but one scalar sweep each; the
    // micro-benchmark (OptiFlightC/tests/ad_microbench.cpp) measured the vector forward sweep
    // ≈ 2× faster on every step tape of this project. MMS_SPARSE_JAC=rev selects
    // the reverse driver.
    void jacobian(CppAD::ADFun<double>& tape, const double* x, double* jac) {
        x_.assign(x, x + n_);
        static const bool rev = [] {
            const char* e = std::getenv("MMS_SPARSE_JAC");
            return e && std::string(e) == "rev";
        }();
        jac_colors_ = rev ? tape.sparse_jac_rev(x_, jsub_, jpat_, "cppad", jwork_)
                          : tape.sparse_jac_for(n_, x_, jsub_, jpat_, "cppad", jwork_);
        const DblVec& v = jsub_.val();
        for (size_t k = 0; k < jidx_.size(); ++k) jac[jidx_[k]] = v[k];
    }

    void hessian(CppAD::ADFun<double>& tape, const double* x, const double* w, double* hes) {
        x_.assign(x, x + n_);
        w_.assign(w, w + m_);
        hes_colors_ = tape.sparse_hes(x_, w_, hsub_, hpat_, "cppad.symmetric", hwork_);
        const DblVec& v = hsub_.val();
        for (size_t k = 0; k < hidx_.size(); ++k) hes[hidx_[k]] = v[k];
    }

private:
    size_t n_ = 0, m_ = 0;
    bool   ready_ = false;
    size_t jac_colors_ = 0, hes_colors_ = 0;
    DblVec x_, w_;
    CppAD::sparse_rc<SizeVec>          jpat_, hpat_;
    CppAD::sparse_rcv<SizeVec, DblVec> jsub_, hsub_;
    std::vector<size_t>                jidx_, hidx_;
    CppAD::sparse_jac_work             jwork_;
    CppAD::sparse_hes_work             hwork_;
};

// ── Derivatives of one collocation-step tape (shared by the DynJacCppAD* structs)
// Owns the reusable input / weight buffers (Module 2: no allocation per step) and
// the sparse drivers (Module 3). MMS_SPARSE_AD=0 keeps the legacy dense drivers,
// whose results are bit-identical to the code before both modules.
struct StepTapeDerivs {
    std::vector<double> ax;   // tape inputs of the current step (filled by the owner)
    std::vector<double> w;    // dense path: multipliers as a CppAD vector
    SparseTape          sparse;

    // jac: m×n row-major. Only the entries of `mask` are written; the caller zero-
    // initialises its buffer once and reuses it.
    template <class PatternFn>
    void jacobian(CppAD::ADFun<double>& tape, const std::vector<bool>& mask, PatternFn hess_pattern,
                  double* jac) {
        if (sparseADEnabled()) {
            if (!sparse.ready()) sparse.init(tape, mask, hess_pattern());
            sparse.jacobian(tape, ax.data(), jac);
            return;
        }
        const std::vector<double> raw = tape.Jacobian(ax);
        for (size_t i = 0; i < raw.size(); ++i) jac[i] = mask[i] ? raw[i] : 0.0;
    }

    // hes: n×n row-major. The sparse path writes only the pattern pairs (a ≥ b),
    // which are the only entries DynamicsBlock reads.
    template <class PatternFn>
    void hessian(CppAD::ADFun<double>& tape, const std::vector<bool>& mask, PatternFn hess_pattern,
                 const double* wt, double* hes) {
        const size_t m = tape.Range();
        if (sparseADEnabled()) {
            if (!sparse.ready()) sparse.init(tape, mask, hess_pattern());
            sparse.hessian(tape, ax.data(), wt, hes);
            return;
        }
        w.assign(wt, wt + m);
        const std::vector<double> h = tape.Hessian(ax, w);
        std::copy(h.begin(), h.end(), hes);
    }
};

} // namespace OB::ocp
