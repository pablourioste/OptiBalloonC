#include "balloon/ocp/ConstraintSet.hpp"
#include "balloon/utils/runLog.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <unordered_map>

namespace OB::ocp {

int ConstraintSet::rows() const {
    int m = 0;
    for (const auto& b : blocks_) m += b->rows();
    return m;
}

int ConstraintSet::nonZeros() const {
    JacWriter counter(false, nullptr, nullptr, nullptr);
    int row0 = 0;
    for (const auto& b : blocks_) { b->jacobian(nullptr, row0, counter); row0 += b->rows(); }
    return counter.count();
}

void ConstraintSet::bounds(std::vector<double>& g_l, std::vector<double>& g_u) const {
    for (const auto& b : blocks_) b->bounds(g_l, g_u);
}

std::vector<double> ConstraintSet::eval(const std::vector<double>& xs) const {
    std::vector<double> g;
    g.reserve(rows());
    for (const auto& b : blocks_) {
        runlog::BlockScope ps(0, runlog::profileEnabled() ? b->name() : std::string());
        b->eval(xs.data(), g);
    }
    return g;
}

void ConstraintSet::jacobian(bool value_mode, int* row, int* col, double* values,
                             const double* xs) const {
    JacWriter J(value_mode, row, col, values);
    int row0 = 0;
    for (const auto& b : blocks_) {
        runlog::BlockScope ps(1, (value_mode && runlog::profileEnabled()) ? b->name() : std::string());
        b->jacobian(value_mode ? xs : nullptr, row0, J);
        row0 += b->rows();
    }
}

void ConstraintSet::hessian(const double* xs, const double* lambda, HessWriter& H) const {
    int row0 = 0;
    for (const auto& b : blocks_) {
        runlog::BlockScope ps(2, (H.values() && runlog::profileEnabled()) ? b->name() : std::string());
        b->hessian(H.values() ? xs : nullptr, H.values() ? lambda + row0 : nullptr, H);
        row0 += b->rows();
    }
}

std::function<std::vector<double>(const std::vector<double>&)> ConstraintSet::evalFn() const {
    return [this](const std::vector<double>& xs) { return eval(xs); };
}

std::function<void(bool, int*, int*, double*, const double*)> ConstraintSet::jacobianFn() const {
    return [this](bool v, int* r, int* c, double* val, const double* xs) { jacobian(v, r, c, val, xs); };
}

std::string ConstraintSet::labelOf(int row) const {
    int row0 = 0;
    for (const auto& b : blocks_) {
        if (row < row0 + b->rows()) return b->name() + "[" + std::to_string(row - row0) + "]";
        row0 += b->rows();
    }
    return "?[" + std::to_string(row) + "]";
}

void ConstraintSet::printLayout() const {
    if (!runlog::verbose()) return;   // compact run: layout is only a debugging aid
    int row0 = 0;
    std::cout << "  [OCP] Constraint layout (" << rows() << " rows, "
              << nonZeros() << " Jacobian non-zeros)\n";
    for (const auto& b : blocks_) {
        std::cout << "    " << std::setw(22) << std::left << b->name() << std::right
                  << " rows " << std::setw(6) << row0 << " .. "
                  << std::setw(6) << row0 + b->rows() - 1 << "  (" << b->rows() << ")\n";
        row0 += b->rows();
    }
}

int ConstraintSet::checkJacobian(const std::vector<double>& xs, double h,
                                 double rel_tol, bool verbose) const {
    const int n = static_cast<int>(xs.size());
    const int nnz = nonZeros();

    std::vector<int> r(nnz), c(nnz);
    std::vector<double> v(nnz);
    jacobian(false, r.data(), c.data(), nullptr, xs.data());
    jacobian(true, nullptr, nullptr, v.data(), xs.data());

    // Sparse analytic Jacobian (duplicates are summed, as IPOPT does).
    auto key = [n](int row, int col) { return static_cast<long long>(row) * n + col; };
    std::unordered_map<long long, double> A;
    for (int k = 0; k < nnz; ++k) A[key(r[k], c[k])] += v[k];

    int n_bad = 0;
    std::vector<double> xp = xs, xm = xs;
    for (int j = 0; j < n; ++j) {
        const double hj = h * std::max(1.0, std::abs(xs[j]));
        xp[j] = xs[j] + hj;
        xm[j] = xs[j] - hj;
        const auto gp = eval(xp);
        const auto gm = eval(xm);
        xp[j] = xm[j] = xs[j];

        for (int i = 0; i < static_cast<int>(gp.size()); ++i) {
            const double fd = (gp[i] - gm[i]) / (2.0 * hj);
            const auto it = A.find(key(i, j));
            const bool in_pattern = (it != A.end());
            const double an = in_pattern ? it->second : 0.0;
            const double err = std::abs(an - fd);
            const double ref = std::max(1.0, std::abs(fd));
            if (err > rel_tol * ref) {
                ++n_bad;
                if (verbose || n_bad <= 20)
                    std::cout << "  [JAC-CHECK] " << labelOf(i) << "  col " << j
                              << (in_pattern ? "" : " (MISSING from pattern)")
                              << "  analytic=" << an << "  fd=" << fd << "\n";
            }
        }
    }
    std::cout << "  [JAC-CHECK] " << (n_bad == 0 ? "OK" : "MISMATCHES: " + std::to_string(n_bad))
              << " (" << nnz << " non-zeros, " << n << " columns)\n";
    return n_bad;
}

} // namespace OB::ocp
