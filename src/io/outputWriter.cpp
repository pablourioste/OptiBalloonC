#include "balloon/io/outputWriter.hpp"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <stdexcept>

#include <nlohmann/json.hpp>

namespace OB {

namespace {

nlohmann::json num(double v) {   // JSON has no Inf/NaN
    return std::isfinite(v) ? nlohmann::json(v) : nlohmann::json(nullptr);
}

nlohmann::json volumes(const std::vector<VolumeDef>& vols) {
    nlohmann::json arr = nlohmann::json::array();
    for (const auto& v : vols) {
        nlohmann::json o;
        o["id"] = v.id;
        o["type"] = v.type;
        o["strictness"] = v.strictness;
        nlohmann::json ned = nlohmann::json::array();
        for (const auto& p : v.vertices_ned) ned.push_back({p.x, p.y, p.z});
        o["vertices_ned"] = ned;
        nlohmann::json geo = nlohmann::json::array();
        for (const auto& g : v.vertices_geo) geo.push_back({g.lat, g.lon, g.alt});
        o["vertices_geo"] = geo;
        arr.push_back(o);
    }
    return arr;
}

} // namespace

void writeTrajectoryJson(const std::string& path, const RunSummary& s, const std::vector<TrajectoryNode>& nodes,
                         const InputData& in, const BalloonModel& b) {
    nlohmann::json j;
    j["summary"] = {
        {"case_name", s.case_name}, {"model_name", s.model_name},
        {"ok", s.ok}, {"status", s.status}, {"flag", s.flag}, {"hessian", s.hessian},
        {"iterations", s.iterations}, {"solve_time_s", s.solve_time_s}, {"objective", s.objective},
        {"N", s.N}, {"n_vars", s.n_vars}, {"n_cons", s.n_cons}, {"jac_nnz", s.jac_nnz}, {"hess_nnz", s.hess_nnz},
        {"alpha", s.alpha}, {"tf_s", s.tf_s}, {"E_f_kj", s.E_f_kj}, {"E_pump_kj", s.E_pump_kj},
        {"alt_min_m", s.alt_min_m}, {"alt_max_m", s.alt_max_m}, {"climb_total_m", s.climb_total_m},
        {"max_constraint_violation", s.max_constraint_violation},
        {"final_pos_error_m", s.final_pos_error_m}, {"nfz_min_clearance_m", num(s.nfz_min_clearance_m)},
        {"J_time_term", s.J_time_term}, {"J_energy_term", s.J_energy_term},
        {"P_control", s.P_control}, {"P_state", s.P_state}, {"J_soft", s.J_soft},
        {"initial_guess", s.initial_guess},
    };

    nlohmann::json arr = nlohmann::json::array();
    for (const auto& n : nodes)
        arr.push_back({{"t", n.t}, {"x", n.x}, {"y", n.y}, {"z", n.z}, {"alt_m", n.alt_m},
                       {"lat", n.lat}, {"lon", n.lon}, {"E_kj", n.E_kj}, {"vz_cmd", n.vz_cmd},
                       {"wx", n.wx}, {"wy", n.wy}, {"wz", n.wz}, {"ground_speed", n.ground_speed},
                       {"power_kw", n.power_kw}, {"rho", n.rho}, {"T_K", n.T_K}, {"P_Pa", n.P_Pa}});
    j["trajectory"] = arr;

    nlohmann::json wind = nlohmann::json::array();
    for (const auto& p : in.wind.points())
        wind.push_back({{"alt", p.altitude_m}, {"wind_speed", {p.wind_speed.x, p.wind_speed.y, p.wind_speed.z}}});
    j["wind_profile"] = {{"points", wind}, {"half_width_m", in.wind.halfWidth()}};

    j["balloon"] = {{"name", b.name}, {"alt_min_m", b.alt_min_m}, {"alt_max_m", b.alt_max_m},
                    {"vz_max_mps", b.vz_max_mps}, {"energy_max_kj", b.energy_max_kj},
                    {"p_avionics_kw", b.p_avionics_kw}, {"c1_pump_kj_per_m", b.c1_pump_kj_per_m},
                    {"c2_pump_kj_s_per_m2", b.c2_pump_kj_s_per_m2}, {"pump_power_max_kw", b.pump_power_max_kw}};

    j["boundaries"] = {
        {"ref_geo", {in.ref_geo.lat, in.ref_geo.lon, in.ref_geo.alt}},
        {"start_ned", {in.start.coord_ned.x, in.start.coord_ned.y, in.start.coord_ned.z}},
        {"end_ned", {in.end.coord_ned.x, in.end.coord_ned.y,
                     in.end.coord_ned.z ? nlohmann::json(*in.end.coord_ned.z) : nlohmann::json(nullptr)}},
    };
    nlohmann::json wps = nlohmann::json::array();
    for (size_t i = 0; i < in.intermediate.coords_ned.size(); ++i) {
        const auto& c = in.intermediate.coords_ned[i];
        wps.push_back({{"ned", {c.x, c.y, c.z ? nlohmann::json(*c.z) : nlohmann::json(nullptr)}},
                       {"strictness", in.intermediate.strictness[i]}});
    }
    j["waypoints"] = wps;
    j["NFZ"] = volumes(in.NFZs);
    j["Geo"] = volumes(in.GEO);

    std::ofstream f(path);
    if (!f.is_open()) throw std::runtime_error("Cannot write " + path);
    f << std::setw(1) << j << "\n";
}

void writeTrajectoryCsv(const std::string& path, const std::vector<TrajectoryNode>& nodes) {
    std::ofstream f(path);
    if (!f.is_open()) throw std::runtime_error("Cannot write " + path);
    f << "t,x,y,z,alt_m,lat,lon,E_kj,vz_cmd,wx,wy,wz,ground_speed,power_kw,rho,T_K,P_Pa\n";
    f << std::setprecision(10);
    for (const auto& n : nodes)
        f << n.t << ',' << n.x << ',' << n.y << ',' << n.z << ',' << n.alt_m << ',' << n.lat << ',' << n.lon << ','
          << n.E_kj << ',' << n.vz_cmd << ',' << n.wx << ',' << n.wy << ',' << n.wz << ',' << n.ground_speed << ','
          << n.power_kw << ',' << n.rho << ',' << n.T_K << ',' << n.P_Pa << '\n';
}

} // namespace OB
