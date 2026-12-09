#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  VarSpace — layout + scaling of the NLP decision vector
//
//  Replaces, in every direct-collocation use case, the trio
//      struct Idx {...}; idx.T = 1; idx.de = idx.T + N; ...
//      for (i<N) scale[idx.T+i] = Scale_T; ...
//      auto unscale_variables = [&](...) {...};
//  with a single declaration per variable:
//      idx.T = vs.addBlock(N, Scale_T);
//
//  Convention (unchanged from the legacy code): IPOPT works with SCALED
//  variables  x_s = x_real / scale.  Every constraint block receives the scaled
//  pointer and asks VarSpace for real values, so the chain-rule factor
//  d x_real / d x_s = scale(col) is applied in exactly one place.
// ─────────────────────────────────────────────────────────────────────────────
#include <vector>
#include <cassert>

namespace OB::ocp {

class VarSpace {
public:
    // Single scalar variable (e.g. tf). Returns its column.
    int addScalar(double scale) { return addBlock(1, scale); }

    // Block of n consecutive variables sharing one scale (one per node, or the
    // waypoint s-variables). Returns the column of the first element.
    int addBlock(int n, double scale) {
        const int base = static_cast<int>(scale_.size());
        scale_.insert(scale_.end(), n, scale);
        return base;
    }

    int size() const { return static_cast<int>(scale_.size()); }
    double scale(int col) const { return scale_[col]; }
    const std::vector<double>& scales() const { return scale_; }

    double real(const double* xs, int col) const { return xs[col] * scale_[col]; }

    // Real-valued copy of a block (n entries starting at base).
    std::vector<double> realBlock(const double* xs, int base, int n) const {
        std::vector<double> out(n);
        for (int i = 0; i < n; ++i) out[i] = xs[base + i] * scale_[base + i];
        return out;
    }

    std::vector<double> unscale(const std::vector<double>& xs) const {
        assert(static_cast<int>(xs.size()) == size());
        std::vector<double> xr(xs.size());
        for (int i = 0; i < size(); ++i) xr[i] = xs[i] * scale_[i];
        return xr;
    }

    // In-place real → scaled (used on x0, lb, ub once they are filled in real units).
    void toScaled(std::vector<double>& v) const {
        assert(static_cast<int>(v.size()) == size());
        for (int i = 0; i < size(); ++i) v[i] /= scale_[i];
    }

private:
    std::vector<double> scale_;
};

} // namespace OB::ocp
