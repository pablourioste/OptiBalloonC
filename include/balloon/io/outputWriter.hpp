#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  outputWriter — trajectory.json / trajectory.csv
//
//  trajectory.json is self-contained for the viewer (viz/plot_balloon_3d.py):
//  run summary, one record per collocation node, the wind profile samples, the
//  NFZ / GEO polyhedra in NED and the boundary points. trajectory.csv has the
//  node table only (columns of TrajectoryNode, same names as the JSON keys).
// ─────────────────────────────────────────────────────────────────────────────
#include <string>
#include <vector>

#include "balloon/io/inputData.hpp"
#include "balloon/models/balloonModel.hpp"

namespace OB {

// One collocation node, in physical units.
struct TrajectoryNode {
    double t = 0;                  // time since start [s]
    double x = 0, y = 0, z = 0;    // NED position [m] (z = −alt)
    double alt_m = 0;              // altitude MSL [m]
    double lat = 0, lon = 0;       // WGS84 [deg]
    double E_kj = 0;               // accumulated energy [kJ]
    double vz_cmd = 0;             // commanded vertical speed (NED, >0 down) [m/s]
    double wx = 0, wy = 0, wz = 0; // wind at the node (NED) [m/s]
    double ground_speed = 0;       // |(ẋ, ẏ)| [m/s]
    double power_kw = 0;           // Ė = P_avionics + pump [kW]
    double rho = 0, T_K = 0, P_Pa = 0;   // ISA density [kg/m³], temperature [K], pressure [Pa]
};

// Run summary (also printed by main and used by the tests).
struct RunSummary {
    std::string case_name, model_name, status, flag, hessian;
    bool   ok = false;
    int    iterations = -1, N = 0, n_vars = 0, n_cons = 0, jac_nnz = 0, hess_nnz = 0;
    double solve_time_s = 0, objective = 0, alpha = 0;
    double tf_s = 0, E_f_kj = 0, E_pump_kj = 0, alt_min_m = 0, alt_max_m = 0;
    double climb_total_m = 0;              // Σ|Δh| over the nodes
    double max_constraint_violation = 0;   // max over rows of the scaled violation
    double final_pos_error_m = 0;          // |p(t_f) − B| horizontal
    double nfz_min_clearance_m = 0;        // min over nodes of max_f sd_f (hard NFZs), +∞ if none
    double J_time_term = 0, J_energy_term = 0, P_control = 0, P_state = 0, J_soft = 0;
    std::string initial_guess;             // description of the initial guess used
};

void writeTrajectoryJson(const std::string& path, const RunSummary& s, const std::vector<TrajectoryNode>& nodes,
                         const InputData& in, const BalloonModel& b);
void writeTrajectoryCsv(const std::string& path, const std::vector<TrajectoryNode>& nodes);

} // namespace OB
