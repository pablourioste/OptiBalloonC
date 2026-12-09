#include <cstddef>
#include <cstdint>
#include <vector>
#include <functional>
#include <iostream>
#include <algorithm>
#include <cstdlib>
#include <string>
#include <sstream>
#include <iomanip>
// Copied from OptiFlightC/src/solver/solver.cpp (namespace MMS → OB); decoupled
// from the aircraft InputData and from the benchmark-only global overrides.
#include "IpIpoptApplication.hpp"
#include "IpSolveStatistics.hpp"
#include "IpTNLP.hpp"
#include "balloon/solver.hpp"
#include "balloon/utils/runLog.hpp"

using namespace Ipopt;

class IpoptProblem : public TNLP {
public:
    std::vector<double> x_init, lb, ub, g_l, g_u, final_x, last_x;
    double final_obj = 0.0;
    bool has_last_x = false;
    OB::runlog::CallbackProf prof;   // Module 0: filled only when MMS_SOLVER_PROFILE=1
    std::function<double(const std::vector<double>&)> cost;
    std::function<std::vector<double>(const std::vector<double>&)> grad_cost;
    std::function<std::vector<double>(const std::vector<double>&)> constraints;

    // Analytical Jacobian lambda.
    //   val_mode=false → write sparsity (row[], col[])
    //   val_mode=true  → write derivative values[] at current iterate x
    std::function<void(bool val_mode, Index* row, Index* col,
                       Number* values, const Number* x)> jac_analytical;

    const OB::HessianFn* hessian = nullptr;   // nullptr → quasi-Newton
    int jac_nnz_hint = -1;                     // exact Jacobian non-zeros if known (> 0)

    // ── Jacobian sparsity ─────────────────────────────────────────────────────
    struct JacElement { Index row, col; };
    std::vector<JacElement> jac_structure;
    size_t nnz_jac = 0;

    // ── Constructor ───────────────────────────────────────────────────────────
    IpoptProblem(
        const std::vector<double>& x0,
        const std::vector<double>& lb_, const std::vector<double>& ub_,
        const std::vector<double>& gl,  const std::vector<double>& gu,
        std::function<double(const std::vector<double>&)> c,
        std::function<std::vector<double>(const std::vector<double>&)> gc,
        std::function<std::vector<double>(const std::vector<double>&)> cons,
        std::function<void(bool, Index*, Index*, Number*, const Number*)> jac_anal = nullptr)
        : x_init(x0), lb(lb_), ub(ub_), g_l(gl), g_u(gu),
          cost(c), grad_cost(gc), constraints(cons),
          jac_analytical(jac_anal) {}

    // ─────────────────────────────────────────────────────────────────────────

    virtual bool get_nlp_info(Index& n, Index& m, Index& nnz_jac_g,
                               Index& nnz_h_lag, IndexStyleEnum& index_style) override {
        n = static_cast<Index>(lb.size());
        m = static_cast<Index>(g_l.size());
        if (jac_analytical) {
            build_jacobian_sparsity_pattern(n, m);
            nnz_jac_g = static_cast<Index>(jac_structure.size());
        } else {
            nnz_jac_g = n * m;
        }
        nnz_h_lag   = hessian ? static_cast<Index>(hessian->rows.size()) : 0;
        index_style = TNLP::C_STYLE;
        return true;
    }

    virtual bool get_bounds_info(Index n, Number* x_l, Number* x_u,
                                  Index m, Number* g_l_ptr, Number* g_u_ptr) override {
        std::copy(lb.begin(), lb.end(), x_l);
        std::copy(ub.begin(), ub.end(), x_u);
        std::copy(g_l.begin(), g_l.end(), g_l_ptr);
        std::copy(g_u.begin(), g_u.end(), g_u_ptr);
        return true;
    }

    virtual bool get_starting_point(Index n, bool init_x, Number* x,
                                     bool, Number*, Number*, Index, bool, Number*) override {
        if (init_x) std::copy(x_init.begin(), x_init.end(), x);
        return true;
    }

    virtual bool eval_f(Index n, const Number* x, bool, Number& obj_value) override {
        OB::runlog::CallbackScope ps(&prof, OB::runlog::CallbackProf::F);
        last_x.assign(x, x + n);
        has_last_x = true;
        obj_value = cost(last_x);
        return true;
    }

    virtual bool eval_grad_f(Index n, const Number* x, bool, Number* grad_f) override {
        OB::runlog::CallbackScope ps(&prof, OB::runlog::CallbackProf::GRAD);
        if (grad_cost) {
            auto g = grad_cost({x, x + n});
            std::copy(g.begin(), g.end(), grad_f);
            return true;
        }
        std::vector<double> xw(x, x + n);
        for (Index i = 0; i < n; ++i) {
            const double orig = xw[i];
            const double eps  = 1e-9 * std::max(1.0, std::abs(orig));
            xw[i] = orig + eps;  const double fp = cost(xw);
            xw[i] = orig - eps;  const double fm = cost(xw);
            grad_f[i] = (fp - fm) / (2.0 * eps);
            xw[i] = orig;
        }
        return true;
    }

    virtual bool eval_g(Index n, const Number* x, bool, Index, Number* g_ptr) override {
        OB::runlog::CallbackScope ps(&prof, OB::runlog::CallbackProf::G);
        auto gv = constraints({x, x + n});
        std::copy(gv.begin(), gv.end(), g_ptr);
        return true;
    }

    // ── Jacobian evaluation ───────────────────────────────────────────────────
    virtual bool eval_jac_g(Index n, const Number* x, bool,
                             Index m, Index, Index* row, Index* col, Number* values) override {
        // query structure of the jacobian
        if (values == nullptr) {
            if (!jac_analytical) {
                Index k = 0;
                for (Index i = 0; i < m; ++i)
                    for (Index j = 0; j < n; ++j) {
                        row[k] = i; col[k] = j; ++k;
                    }
            } else {
                for (const auto& e : jac_structure) { *row++ = e.row; *col++ = e.col; }
            }
            return true;
        }

        // Values query
        if (!jac_analytical) return true;
        OB::runlog::CallbackScope ps(&prof, OB::runlog::CallbackProf::JAC);

        // Initialise IPOPT's array to 0
        std::fill(values, values + nnz_jac, 0.0);

        // The ConstraintSet writes every non-zero in the order of the structure pass.
        jac_analytical(/*val_mode=*/true, nullptr, nullptr, values, x);
        
        return true;
    }

    // ── Exact Hessian of the Lagrangian (only called with hessian_approximation = exact)
    virtual bool eval_h(Index, const Number* x, bool, Number obj_factor, Index, const Number* lambda,
                        bool, Index, Index* iRow, Index* jCol, Number* values) override {
        if (!hessian) return false;
        if (values == nullptr) {
            std::copy(hessian->rows.begin(), hessian->rows.end(), iRow);
            std::copy(hessian->cols.begin(), hessian->cols.end(), jCol);
            return true;
        }
        OB::runlog::CallbackScope ps(&prof, OB::runlog::CallbackProf::HESS);
        hessian->eval(x, obj_factor, lambda, values);
        return true;
    }

    virtual void finalize_solution(SolverReturn, Index n, const Number* x,
                                    const Number*, const Number*, Index,
                                    const Number*, const Number*, Number obj_value,
                                    const IpoptData*, IpoptCalculatedQuantities*) override {
        final_x.assign(x, x + n);
        final_obj = obj_value;
    }

private:
    // ── Jacobian sparsity pattern builder ─────────────────────────────────────
    // Queries jac_analytical(val_mode=false) once to collect all (row, col) pairs.
    void build_jacobian_sparsity_pattern(Index n, Index m) {
        jac_structure.clear();

        // Buffer for the structure pass. With the exact count from the caller
        // (ConstraintSet::nonZeros) it is sized exactly; otherwise the legacy n*m
        // upper bound, which is O(N²) memory (≈110 MB at N=200 FC, ≈11 GB at
        // N=2000) and was a measurable part of every solve.
        const size_t max_entries = jac_nnz_hint > 0
            ? static_cast<size_t>(jac_nnz_hint)
            : static_cast<size_t>(n) * static_cast<size_t>(m);
        std::vector<Index> r_tmp(max_entries, -1);
        std::vector<Index> c_tmp(max_entries, -1);

        jac_analytical(/*val_mode=*/false, r_tmp.data(), c_tmp.data(), nullptr, x_init.data());

        for (size_t i = 0; i < max_entries; ++i) {
            if (r_tmp[i] == -1 || c_tmp[i] == -1) break;
            jac_structure.push_back({r_tmp[i], c_tmp[i]});
        }

        nnz_jac = jac_structure.size();
    }
};

// ── IPOPT return-code → SolverOutcome ────────────────────────────────────────
static OB::SolverOutcome ipoptStatusToOutcome(ApplicationReturnStatus rc) {
    OB::SolverOutcome o;
    switch (rc) {
        case Solve_Succeeded:
            o.ok = true; o.flag = "OK";
            o.raw_status = "Solve_Succeeded";
            o.message    = "IPOPT converged to optimal solution."; break;
        case Solved_To_Acceptable_Level:
            o.ok = true; o.flag = "OK";
            o.raw_status = "Solved_To_Acceptable_Level";
            o.message    = "IPOPT converged to an acceptable (relaxed-tolerance) solution."; break;
        case Infeasible_Problem_Detected:
            o.flag = "INFEASIBLE"; o.raw_status = "Infeasible_Problem_Detected";
            o.message = "IPOPT detected the problem is infeasible."; break;
        case Search_Direction_Becomes_Too_Small:
            o.flag = "INFEASIBLE"; o.raw_status = "Search_Direction_Becomes_Too_Small";
            o.message = "Search direction collapsed — likely infeasible or degenerate."; break;
        case Diverging_Iterates:
            o.flag = "INFEASIBLE"; o.raw_status = "Diverging_Iterates";
            o.message = "Iterates diverged."; break;
        case Restoration_Failed:
            o.flag = "RESTORATION_FAILED"; o.raw_status = "Restoration_Failed";
            o.message = "IPOPT restoration phase failed to recover feasibility."; break;
        case Maximum_Iterations_Exceeded:
            o.flag = "MAX_ITER"; o.raw_status = "Maximum_Iterations_Exceeded";
            o.message = "IPOPT exhausted max_iter without converging."; break;
        case Maximum_CpuTime_Exceeded:
            o.flag = "MAX_ITER"; o.raw_status = "Maximum_CpuTime_Exceeded";
            o.message = "IPOPT exceeded max_cpu_time without converging."; break;
        case User_Requested_Stop:
            o.flag = "EXCEPTION"; o.raw_status = "User_Requested_Stop";
            o.message = "Solve aborted by user/intermediate callback."; break;
        case Invalid_Number_Detected:
            o.flag = "EXCEPTION"; o.raw_status = "Invalid_Number_Detected";
            o.message = "NaN/Inf detected — check geometry or initial guess."; break;
        default:
            o.flag = "EXCEPTION"; o.raw_status = "Ipopt_Error";
            o.message = "IPOPT returned a non-recoverable error code."; break;
    }
    return o;
}

// ── Module 0: per-callback / per-block timing report (MMS_SOLVER_PROFILE=1) ──
static void printSolverProfile(const OB::runlog::CallbackProf& p, double solve_ms, int iters) {
    using P = OB::runlog::CallbackProf;
    static const char* names[P::COUNT] = {"f", "grad", "g", "jac", "hess"};
    const double eval_ms = p.evalTotalMs();
    std::ostringstream o;
    o << std::fixed << std::setprecision(1);
    o << "  [SOLVER-PROF] ";
    for (int i = 0; i < P::COUNT; ++i)
        o << names[i] << "=" << p.ms[i] << "ms(" << p.calls[i] << ") ";
    o << "\n  [SOLVER-PROF] total=" << solve_ms << "ms  callbacks=" << eval_ms << "ms ("
      << (solve_ms > 0 ? 100.0 * eval_ms / solve_ms : 0.0) << "%)  ipopt-internal="
      << solve_ms - eval_ms << "ms  iters=" << iters;
    if (iters > 0) o << "  eval/iter=" << eval_ms / iters << "ms";
    o << "\n";
    // Per-block breakdown of the ConstraintSet callbacks (eval / jac / hess).
    for (const auto& b : OB::runlog::blockProf())
        o << "  [SOLVER-PROF]   block " << std::left << std::setw(22) << b.name << std::right
          << " g=" << std::setw(8) << b.ms[0] << "ms  jac=" << std::setw(8) << b.ms[1]
          << "ms  hess=" << std::setw(8) << b.ms[2] << "ms\n";
    std::cout << o.str() << std::defaultfloat;
}

// ── Public entry point ────────────────────────────────────────────────────────
std::vector<double> solve_problem(
    const std::vector<double>& x0,
    const std::vector<double>& lb, const std::vector<double>& ub,
    const std::vector<double>& g_l, const std::vector<double>& g_u,
    const std::function<double(const std::vector<double>&)>& cost,
    const std::function<std::vector<double>(const std::vector<double>&)>& grad_cost,
    const std::function<std::vector<double>(const std::vector<double>&)>& constraints,
    const std::function<void(bool, Index*, Index*, Number*, const Number*)>& jac_analytical,
    OB::SolverOutcome* outcome,
    const OB::IpoptSettings& ipopt,
    const OB::HessianFn* hessian,
    int jac_nnz,
    bool use_ipopt_warm_start)
{
    SmartPtr<IpoptProblem> nlp = new IpoptProblem(
        x0, lb, ub, g_l, g_u, cost, grad_cost, constraints, jac_analytical);
    nlp->hessian = (hessian && hessian->eval) ? hessian : nullptr;
    const bool legacy_jac_buf = [] {
        const char* e = std::getenv("MMS_LEGACY_JAC_BUF");
        return e && std::string(e) == "1";
    }();
    nlp->jac_nnz_hint = legacy_jac_buf ? -1 : jac_nnz;
    SmartPtr<IpoptApplication> app = IpoptApplicationFactory();

    // Print. Full IPOPT log in verbose mode (default; tests/benchmark parse it);
    // compact runs (src/main.cpp) get a one-line summary below instead.
    // IPOPT's own timing statistics (linear solver vs rest) need the full log, so they
    // are only requested with profiling AND --verbose / MMS_VERBOSE=1.
    const bool compact = !OB::runlog::verbose();
    const bool profile = OB::runlog::profileEnabled();
    app->Options()->SetIntegerValue("print_level", compact ? 0 : 5);
    if (profile && !compact) app->Options()->SetStringValue("print_timing_statistics", "yes");
    OB::runlog::resetBlockProf();
    app->Options()->SetStringValue("sb", "yes");

    // Derivatives
    // Exact Hessian when the use case supplies one, quasi-Newton otherwise.
    app->Options()->SetStringValue("hessian_approximation", nlp->hessian ? "exact" : "limited-memory");
    std::cout << "  [SOLVER] Hessian: " << (nlp->hessian ? "exact (analytic, "
                 + std::to_string(nlp->hessian->rows.size()) + " non-zeros)" : std::string("L-BFGS")) << "\n";
    // Debug aid: MMS_DERIVATIVE_TEST=1 runs IPOPT's finite-difference check of
    // the gradient, the Jacobian and (with an exact Hessian) the Hessian.
    if (const char* dt = std::getenv("MMS_DERIVATIVE_TEST"); dt && std::string(dt) == "1") {
        app->Options()->SetStringValue("derivative_test", nlp->hessian ? "second-order" : "first-order");
        app->Options()->SetNumericValue("derivative_test_tol", 1e-4);
        app->Options()->SetStringValue("derivative_test_print_all", "no");
    }
    app->Options()->SetStringValue("limited_memory_update_type",    ipopt.limited_memory_update_type);
    app->Options()->SetIntegerValue("limited_memory_max_history",   ipopt.limited_memory_max_history);
    app->Options()->SetStringValue("limited_memory_initialization", ipopt.limited_memory_initialization);
    app->Options()->SetNumericValue("limited_memory_init_val",      ipopt.limited_memory_init_val);
    // Hybrid: we supply exact values ourselves (analytical + FD).
    // Pure-FD: IPOPT computes values but uses our pre-detected sparsity pattern.
    app->Options()->SetStringValue("jacobian_approximation",
        jac_analytical ? "exact" : "finite-difference-values");

    // Convergence
    const double eff_tol      = ipopt.tol;
    const double eff_acc_tol  = std::max(ipopt.acceptable_tol, eff_tol * 10.0);
    app->Options()->SetNumericValue("tol",             eff_tol);
    app->Options()->SetNumericValue("acceptable_tol",  eff_acc_tol);
    app->Options()->SetIntegerValue("max_iter",        ipopt.max_iter);
    app->Options()->SetNumericValue("max_cpu_time",    ipopt.max_cpu_time);
    app->Options()->SetNumericValue("dual_inf_tol",    std::max(1e-2, eff_tol));
    app->Options()->SetNumericValue("constr_viol_tol", ipopt.constr_viol_tol);
    app->Options()->SetNumericValue("compl_inf_tol",   std::min(1e-2, std::max(1e-4, eff_tol)));

    // Scaling and barrier
    app->Options()->SetStringValue("mu_strategy",        ipopt.mu_strategy);
    app->Options()->SetStringValue("nlp_scaling_method", ipopt.nlp_scaling_method);
    app->Options()->SetNumericValue("mu_init",           ipopt.mu_init);

    // Linear solver: MUMPS fill-reducing ordering (settings: IPOPT.linear_solver;
    // optional benchmark override via MMS_MUMPS_PIVOT_ORDER).
    int eff_mumps_order = ipopt.mumps_pivot_order;
    if (const char* env_po = std::getenv("MMS_MUMPS_PIVOT_ORDER"); env_po && *env_po) {
        eff_mumps_order = std::atoi(env_po);
    }
    app->Options()->SetIntegerValue("mumps_pivot_order", eff_mumps_order);

    // Warm start — only tighten barrier if the initial point is near-feasible.
    if (use_ipopt_warm_start) {
        app->Options()->SetStringValue("warm_start_init_point",       "yes");
        app->Options()->SetNumericValue("warm_start_bound_push",       ipopt.warm_start_bound_push);
        app->Options()->SetNumericValue("warm_start_bound_frac",       ipopt.warm_start_bound_frac);
        app->Options()->SetNumericValue("warm_start_slack_bound_push", ipopt.warm_start_slack_bound_push);
        app->Options()->SetNumericValue("warm_start_slack_bound_frac", ipopt.warm_start_slack_bound_frac);
        app->Options()->SetNumericValue("warm_start_mult_bound_push",  ipopt.warm_start_mult_bound_push);
        app->Options()->SetNumericValue("warm_start_mult_init_max",    ipopt.warm_start_mult_init_max);
    }

    if (app->Initialize() != Solve_Succeeded) {
        if (outcome) {
            outcome->ok = false; outcome->flag = "EXCEPTION";
            outcome->raw_status = "Initialize_Failed";
            outcome->message    = "IPOPT initialization failed.";
        }
        return x0;
    }

    const auto t_solve0 = OB::runlog::Clock::now();
    const ApplicationReturnStatus rc = app->OptimizeTNLP(nlp);
    const double solve_ms = OB::runlog::msSince(t_solve0);
    const OB::SolverOutcome out_local = ipoptStatusToOutcome(rc);
    int n_iter = -1;
    {
        SmartPtr<SolveStatistics> stats = app->Statistics();
        if (IsValid(stats)) n_iter = stats->IterationCount();
    }
    if (outcome) {
        *outcome = out_local;
        outcome->iterations   = n_iter;
        outcome->solve_time_s = solve_ms / 1000.0;
        outcome->objective    = nlp->final_obj;
    }
    OB::runlog::noteSolve(solve_ms / 1000.0, n_iter);
    if (compact)
        std::cout << "  [IPOPT] " << out_local.raw_status << " | " << n_iter << " iterations | "
                  << std::fixed << std::setprecision(2) << solve_ms / 1000.0 << " s\n"
                  << std::defaultfloat;
    if (profile) printSolverProfile(nlp->prof, solve_ms, n_iter);
    return out_local.ok ? nlp->final_x : (nlp->has_last_x ? nlp->last_x : x0);
}