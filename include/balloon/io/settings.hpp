#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  Settings — solver / discretisation / penalty configuration (settings.json)
//
//  Clean version of OptiFlightC/include/mms/settings.hpp. The IPOPT block keeps
//  the same fields, defaults and JSON layout (optimization.IPOPT.{convergence,
//  barrier, derivatives, linear_solver, warmstart}); the aircraft-specific
//  penalties are replaced by a single balloon penalty set.
//
//  settings.json is looked up next to the input file (same rule as OptiFlightC).
//  Every key is optional: a missing key keeps the default written here.
// ─────────────────────────────────────────────────────────────────────────────
#include <string>

namespace OB {

struct IpoptSettings {
    // Convergence
    double tol             = 1e-6;    // primary convergence tolerance
    double acceptable_tol  = 1e-4;    // relaxed fallback tolerance
    int    max_iter        = 3000;    // iteration cap
    double max_cpu_time    = 120.0;   // wall-time budget (s)
    double constr_viol_tol = 1e-6;    // constraint (feasibility) tolerance
    // Barrier / scaling
    std::string mu_strategy        = "adaptive";        // barrier (mu) update strategy
    std::string nlp_scaling_method = "gradient-based";  // automatic problem scaling
    double      mu_init            = 0.1;               // initial barrier parameter
    // Derivatives
    std::string hessian_approximation         = "exact";   // "exact" | "limited-memory"
    std::string limited_memory_update_type    = "bfgs";
    int         limited_memory_max_history    = 25;
    std::string limited_memory_initialization = "scalar1";
    double      limited_memory_init_val       = 1.0;
    // Warm start (only used when the caller asks for an IPOPT warm start)
    double warm_start_bound_push       = 1e-6;
    double warm_start_bound_frac       = 1e-6;
    double warm_start_slack_bound_push = 1e-6;
    double warm_start_slack_bound_frac = 1e-3;
    double warm_start_mult_bound_push  = 1e-6;
    double warm_start_mult_init_max    = 1e6;
    // Linear solver (MUMPS ordering: 0 AMD, 2 AMF, 3 SCOTCH, 4 PORD, 5 METIS, 6 QAMD, 7 auto)
    int mumps_pivot_order = 7;
};

// Weights of the quadratic regularisation terms of CostModel (scaled variables).
struct PenaltySettings {
    double w_dvz = 1e-2;   // control group: smoothness Σ(Δv_z)²/dt_nom
    double w_vz2 = 1e-3;   // control group: magnitude  Σ v̄_z²·dt_nom
    double w_dz  = 1e-3;   // state group:   smoothness Σ(Δz)²/dt_nom
};

// β ∈ [0,1] → group weight  k·β^γ,  k = share/(1 − share)  (same mapping as UC-OP-UF-07).
struct BetaMappingSettings {
    double penalty_max_share = 0.1;
    double gamma_control     = 1.0;
    double gamma_state       = 1.0;
};

// Maximum weights of the soft domain terms (strictness ∈ (0,1) scales them linearly).
struct SoftWeights {
    double avoidance     = 1.0;   // soft NFZ
    double coverage      = 1.0;   // soft GEO
    double intermediates = 1.0;   // soft waypoints
};

struct ConstraintSettings {
    double nfz_avoidance_buffer_m   = 500.0;   // ε of NfzBlock: keep this far OUTSIDE hard NFZs
    double geo_containment_buffer_m = 200.0;   // ε of GeoBlock: keep this far INSIDE hard GEOs
    double soft_influence_m         = 5000.0;  // influence band of the soft NFZ/GEO costs
};

struct InitialGuessSettings {
    std::string strategy          = "layer_mix";   // "layer_mix" | "graph" | "linear"
    double      altitude_step_m   = 250.0;         // altitude grid of the layer search
    int         substeps_per_node = 20;            // forward-integration sub-steps per interval
};

struct CheckSettings {
    bool jacobian = false;   // ConstraintSet::checkJacobian at x0 before solving
    bool hessian  = false;   // LagrangianHessian::check at x0 before solving (small N!)
};

struct Settings {
    int                  N_default = 80;
    IpoptSettings        ipopt;
    PenaltySettings      penalties;
    BetaMappingSettings  beta_mapping;
    SoftWeights          soft;
    ConstraintSettings   constraints;
    InitialGuessSettings initial_guess;
    CheckSettings        checks;
};

// Reads settings.json; returns defaults (and prints a note) if the file is missing.
Settings readSettings(const std::string& path, bool verbose = true);

} // namespace OB
