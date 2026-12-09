// ─────────────────────────────────────────────────────────────────────────────
//  readSettings — settings.json → Settings
//  (clean version of OptiFlightC/src/models/readSettings.cpp; same IPOPT layout)
// ─────────────────────────────────────────────────────────────────────────────
#include "balloon/io/settings.hpp"

#include <fstream>
#include <iostream>
#include <stdexcept>

#include <nlohmann/json.hpp>

namespace OB {

namespace {

// Assign j[key] to out when present (keeps the default otherwise).
template <class T>
void get(const nlohmann::json& j, const char* key, T& out) {
    if (j.contains(key) && !j[key].is_null()) out = j[key].get<T>();
}

} // namespace

Settings readSettings(const std::string& path, bool verbose) {
    Settings s;
    std::ifstream f(path);
    if (!f.is_open()) {
        if (verbose) std::cout << "  [settings] " << path << " not found: using built-in defaults\n";
        return s;
    }
    nlohmann::json j;
    try {
        f >> j;
    } catch (const nlohmann::json::parse_error& e) {
        throw std::runtime_error("JSON parse error in " + path + ": " + e.what());
    }

    if (j.contains("discretization")) get(j["discretization"], "N_default", s.N_default);

    if (j.contains("optimization")) {
        const auto& o = j["optimization"];
        if (o.contains("IPOPT")) {
            const auto& ip = o["IPOPT"];
            auto& I = s.ipopt;
            if (ip.contains("convergence")) {
                const auto& c = ip["convergence"];
                get(c, "tol", I.tol);
                get(c, "acceptable_tol", I.acceptable_tol);
                get(c, "max_iter", I.max_iter);
                get(c, "max_cpu_time", I.max_cpu_time);
                get(c, "constr_viol_tol", I.constr_viol_tol);
            }
            if (ip.contains("barrier")) {
                const auto& c = ip["barrier"];
                get(c, "mu_strategy", I.mu_strategy);
                get(c, "nlp_scaling_method", I.nlp_scaling_method);
                get(c, "mu_init", I.mu_init);
            }
            if (ip.contains("derivatives")) {
                const auto& c = ip["derivatives"];
                get(c, "hessian_approximation", I.hessian_approximation);
                get(c, "limited_memory_update_type", I.limited_memory_update_type);
                get(c, "limited_memory_max_history", I.limited_memory_max_history);
                get(c, "limited_memory_initialization", I.limited_memory_initialization);
                get(c, "limited_memory_init_val", I.limited_memory_init_val);
            }
            if (ip.contains("linear_solver")) get(ip["linear_solver"], "mumps_pivot_order", I.mumps_pivot_order);
            if (ip.contains("warmstart")) {
                const auto& c = ip["warmstart"];
                get(c, "bound_push", I.warm_start_bound_push);
                get(c, "bound_frac", I.warm_start_bound_frac);
                get(c, "slack_bound_push", I.warm_start_slack_bound_push);
                get(c, "slack_bound_frac", I.warm_start_slack_bound_frac);
                get(c, "mult_bound_push", I.warm_start_mult_bound_push);
                get(c, "mult_init_max", I.warm_start_mult_init_max);
            }
            if (I.hessian_approximation != "exact" && I.hessian_approximation != "limited-memory")
                throw std::runtime_error("settings: hessian_approximation must be \"exact\" or \"limited-memory\"");
        }
        if (o.contains("penalties")) {
            const auto& p = o["penalties"];
            get(p, "w_dvz", s.penalties.w_dvz);
            get(p, "w_vz2", s.penalties.w_vz2);
            get(p, "w_dz", s.penalties.w_dz);
        }
        if (o.contains("beta_mapping")) {
            const auto& b = o["beta_mapping"];
            get(b, "penalty_max_share", s.beta_mapping.penalty_max_share);
            get(b, "gamma_control", s.beta_mapping.gamma_control);
            get(b, "gamma_state", s.beta_mapping.gamma_state);
        }
        if (o.contains("soft_weights")) {
            const auto& w = o["soft_weights"];
            get(w, "avoidance", s.soft.avoidance);
            get(w, "coverage", s.soft.coverage);
            get(w, "intermediates", s.soft.intermediates);
        }
        if (o.contains("constraints")) {
            const auto& c = o["constraints"];
            if (c.contains("nfz")) get(c["nfz"], "avoidance_buffer_m", s.constraints.nfz_avoidance_buffer_m);
            if (c.contains("geo")) get(c["geo"], "containment_buffer_m", s.constraints.geo_containment_buffer_m);
            get(c, "soft_influence_m", s.constraints.soft_influence_m);
        }
    }

    if (j.contains("initial_guess")) {
        const auto& g = j["initial_guess"];
        get(g, "strategy", s.initial_guess.strategy);
        get(g, "altitude_step_m", s.initial_guess.altitude_step_m);
        get(g, "substeps_per_node", s.initial_guess.substeps_per_node);
        if (s.initial_guess.strategy != "layer_mix" && s.initial_guess.strategy != "graph" &&
            s.initial_guess.strategy != "linear")
            throw std::runtime_error("settings: initial_guess.strategy must be \"layer_mix\", \"graph\" or \"linear\"");
    }

    if (j.contains("checks")) {
        get(j["checks"], "jacobian", s.checks.jacobian);
        get(j["checks"], "hessian", s.checks.hessian);
    }
    return s;
}

} // namespace OB
