#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  solve_problem — IPOPT wrapper (copied from OptiFlightC/include/mms/solver.hpp)
//
//  Differences with OptiFlightC: the problem is fully described by its
//  callbacks, so the aircraft-specific `InputData& in, int N` arguments and the
//  benchmark-only global overrides (cpu time / mu strategy / tol) were removed.
//  SolverOutcome additionally reports the solve time and final objective.
// ─────────────────────────────────────────────────────────────────────────────
#include <functional>
#include <string>
#include <vector>

#include "balloon/io/settings.hpp"

namespace OB {
    // Canonical solver outcome. raw_status is the IPOPT enum name.
    struct SolverOutcome {
        bool        ok          = false;
        std::string flag        = "NOT_RUN";   // OK | INFEASIBLE | RESTORATION_FAILED | MAX_ITER | EXCEPTION
        std::string raw_status;                // e.g. "Solve_Succeeded", "Infeasible_Problem_Detected"
        std::string message;                   // human-readable
        int         iterations  = -1;          // IPOPT iteration count (-1 if unavailable)
        double      solve_time_s = 0.0;        // wall time of OptimizeTNLP [s]
        double      objective    = 0.0;        // final objective value
    };

    // Exact Hessian of the Lagrangian  σ∇²f(x) + Σ_i λ_i ∇²g_i(x)  for IPOPT.
    // rows/cols: lower triangle (row ≥ col, C indexing), fixed for the whole solve;
    // eval writes the values in the same order. Passing nullptr to solve_problem
    // keeps the quasi-Newton (L-BFGS) approximation.
    struct HessianFn {
        std::vector<int> rows, cols;
        std::function<void(const double* x, double obj_factor, const double* lambda, double* values)> eval;
    };
}

std::vector<double> solve_problem(
    const std::vector<double>& x0,
    const std::vector<double>& lb,
    const std::vector<double>& ub,
    const std::vector<double>& g_l,
    const std::vector<double>& g_u,
    const std::function<double(const std::vector<double>&)>& cost,
    const std::function<std::vector<double>(const std::vector<double>&)>& grad_cost,
    const std::function<std::vector<double>(const std::vector<double>&)>& constraints,
    const std::function<void(bool, int*, int*, double*, const double*)>& jac_constraints,
    OB::SolverOutcome* outcome = nullptr,
    const OB::IpoptSettings& ipopt = OB::IpoptSettings{},
    const OB::HessianFn* hessian = nullptr,     // nullptr → L-BFGS; else exact Hessian
    int jac_nnz = -1,                           // exact Jacobian non-zeros (ConstraintSet::nonZeros)
    bool use_ipopt_warm_start = false
);
