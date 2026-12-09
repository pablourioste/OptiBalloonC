#include "balloon/ocp/Hessian.hpp"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <unordered_map>

namespace OB::ocp {

LagrangianHessian::LagrangianHessian(const ConstraintSet& cs, const CostModel& cost)
    : cs_(cs), cost_(cost) {
    std::vector<std::pair<int, int>> pattern;
    {
        HessWriter H(&pattern);
        cost_.hessian(nullptr, 0.0, H);
        cs_.hessian(nullptr, nullptr, H);
    }
    std::unordered_map<long long, int> unique;
    slot_.resize(pattern.size());
    for (size_t k = 0; k < pattern.size(); ++k) {
        const auto [r, c] = pattern[k];
        const long long key = (static_cast<long long>(r) << 32) | static_cast<unsigned>(c);
        auto it = unique.find(key);
        if (it == unique.end()) {
            it = unique.emplace(key, static_cast<int>(fn_.rows.size())).first;
            fn_.rows.push_back(r);
            fn_.cols.push_back(c);
        }
        slot_[k] = it->second;
    }
    fn_.eval = [this](const double* x, double sigma, const double* lambda, double* out) {
        values(x, sigma, lambda, out);
    };
}

void LagrangianHessian::values(const double* xs, double sigma, const double* lambda, double* out) const {
    std::fill(out, out + fn_.rows.size(), 0.0);
    HessWriter H(&slot_, out);
    cost_.hessian(xs, sigma, H);
    cs_.hessian(xs, lambda, H);
}

std::vector<double> LagrangianHessian::gradLagrangian(const std::vector<double>& xs, double sigma,
                                                      const std::vector<double>& lambda) const {
    std::vector<double> g = cost_.gradient(xs);
    for (double& v : g) v *= sigma;
    const int nnz = cs_.nonZeros();
    std::vector<int> r(nnz), c(nnz);
    std::vector<double> v(nnz);
    cs_.jacobian(false, r.data(), c.data(), nullptr, nullptr);
    cs_.jacobian(true, nullptr, nullptr, v.data(), xs.data());
    for (int k = 0; k < nnz; ++k) g[c[k]] += lambda[r[k]] * v[k];
    return g;
}

int LagrangianHessian::check(const std::vector<double>& xs, double sigma, const std::vector<double>& lambda,
                             double h, double rel_tol, bool verbose) const {
    const int n = static_cast<int>(xs.size());
    std::vector<double> vals(fn_.rows.size());
    values(xs.data(), sigma, lambda.data(), vals.data());

    // Analytic Hessian, symmetric, column by column.
    std::vector<std::unordered_map<int, double>> col(n);
    for (size_t k = 0; k < vals.size(); ++k) {
        col[fn_.cols[k]][fn_.rows[k]] += vals[k];
        if (fn_.rows[k] != fn_.cols[k]) col[fn_.rows[k]][fn_.cols[k]] += vals[k];
    }

    int n_bad = 0;
    std::vector<double> xp = xs, xm = xs;
    for (int j = 0; j < n; ++j) {
        const double hj = h * std::max(1.0, std::abs(xs[j]));
        xp[j] = xs[j] + hj;
        xm[j] = xs[j] - hj;
        const auto gp = gradLagrangian(xp, sigma, lambda);
        const auto gm = gradLagrangian(xm, sigma, lambda);
        xp[j] = xm[j] = xs[j];
        for (int i = 0; i < n; ++i) {
            const double fd = (gp[i] - gm[i]) / (2.0 * hj);
            const auto it = col[j].find(i);
            const double an = it == col[j].end() ? 0.0 : it->second;
            if (std::abs(an - fd) > rel_tol * std::max(1.0, std::abs(fd))) {
                ++n_bad;
                if (verbose || n_bad <= 20)
                    std::cout << "  [HESS-CHECK] (" << i << ", " << j << ")"
                              << (it == col[j].end() ? " (MISSING from pattern)" : "")
                              << "  analytic=" << an << "  fd=" << fd << "\n";
            }
        }
    }
    std::cout << "  [HESS-CHECK] " << (n_bad ? "MISMATCHES: " : "OK, mismatches: ") << n_bad
              << " (" << fn_.rows.size() << " non-zeros, " << n << " columns)\n";
    return n_bad;
}

} // namespace OB::ocp
