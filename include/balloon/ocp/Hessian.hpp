#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  LagrangianHessian — exact Hessian of the Lagrangian for IPOPT
//
//      ∇²L = σ ∇²f(x) + Σ_i λ_i ∇²g_i(x)        (scaled variables, lower triangle)
//
//  f is the CostModel, the g_i the rows of the ConstraintSet. Every block and
//  the cost emit their own second derivatives through a HessWriter (same
//  two-pass protocol as the Jacobian); blocks that are linear emit nothing.
//  The structure is collected once at construction and duplicate (row, col)
//  pairs are merged into a single IPOPT entry.
//
//  check() compares the assembled Hessian with central differences of
//  ∇L = σ∇f + Jᵀλ (cost gradient + analytic Jacobian), column by column.
// ─────────────────────────────────────────────────────────────────────────────
#include <vector>

#include "balloon/ocp/ConstraintSet.hpp"
#include "balloon/ocp/CostModel.hpp"
#include "balloon/solver.hpp"

namespace OB::ocp {

class LagrangianHessian {
public:
    LagrangianHessian(const ConstraintSet& cs, const CostModel& cost);

    // Pass &fn() to solve_problem to use the exact Hessian.
    const OB::HessianFn& fn() const { return fn_; }
    int nonZeros() const { return static_cast<int>(fn_.rows.size()); }

    // Values at (xs, σ, λ) in IPOPT order.
    void values(const double* xs, double sigma, const double* lambda, double* out) const;

    // Finite-difference check of every column (n gradient + Jacobian evaluations:
    // use it on small problems). Returns the number of mismatching entries.
    int check(const std::vector<double>& xs, double sigma, const std::vector<double>& lambda,
              double h = 1e-6, double rel_tol = 1e-4, bool verbose = false) const;

private:
    std::vector<double> gradLagrangian(const std::vector<double>& xs, double sigma,
                                       const std::vector<double>& lambda) const;

    const ConstraintSet& cs_;
    const CostModel&     cost_;
    std::vector<int>     slot_;   // k-th emitted pair → unique IPOPT entry
    OB::HessianFn       fn_;
};

} // namespace OB::ocp
