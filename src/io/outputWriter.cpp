#include "balloon/io/outputWriter.hpp"

#include <algorithm>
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

    // 3-D wind field: the features and horizontal slices (total wind = profile + features, NED components)
    // at each feature altitude, on a grid that covers the trajectory and the features. The slices come from
    // the SAME C++ evaluation the solver uses (WindProfile::at), so the viz never re-implements the field.
    if (in.wind.hasFeatures()) {
        nlohmann::json feats = nlohmann::json::array();
        double xlo = 1e30, xhi = -1e30, ylo = 1e30, yhi = -1e30;
        for (const auto& n : nodes) { xlo = std::min(xlo, n.x); xhi = std::max(xhi, n.x); ylo = std::min(ylo, n.y); yhi = std::max(yhi, n.y); }
        std::vector<double> alts;
        for (const auto& f : in.wind.features()) {
            const double ext = f.kind == WindFeature::Kind::Vortex ? 1.8 * f.radius_m : 2.2 * f.sigma_xy_m;
            xlo = std::min(xlo, f.xc - ext); xhi = std::max(xhi, f.xc + ext);
            ylo = std::min(ylo, f.yc - ext); yhi = std::max(yhi, f.yc + ext);
            alts.push_back(f.h0);
            nlohmann::json fj = {{"type", f.kind == WindFeature::Kind::Vortex ? "vortex" : "gaussian"},
                                 {"lat", f.lat}, {"lon", f.lon}, {"north_m", f.xc}, {"east_m", f.yc},
                                 {"alt_m", f.h0}, {"thickness_m", f.sigma_h}};
            if (f.kind == WindFeature::Kind::Vortex)
                fj.update({{"radius_m", f.radius_m}, {"peak_speed_mps", f.peak_mps}, {"rotation", f.sense > 0 ? "ccw" : "cw"}});
            else
                fj.update({{"sigma_m", f.sigma_xy_m}, {"wind_speed", {f.amp.x, f.amp.y, f.amp.z}}});
            feats.push_back(fj);
        }
        std::sort(alts.begin(), alts.end());
        alts.erase(std::unique(alts.begin(), alts.end(), [](double a, double b) { return std::abs(a - b) < 1.0; }), alts.end());
        const int G = 17;
        nlohmann::json slices = nlohmann::json::array();
        for (double h : alts) {
            nlohmann::json xs = nlohmann::json::array(), ys = nlohmann::json::array();
            nlohmann::json WN = nlohmann::json::array(), WE = nlohmann::json::array(), WD = nlohmann::json::array();
            for (int a = 0; a < G; ++a) xs.push_back(xlo + (xhi - xlo) * a / (G - 1));
            for (int c = 0; c < G; ++c) ys.push_back(ylo + (yhi - ylo) * c / (G - 1));
            for (int a = 0; a < G; ++a) {
                nlohmann::json rn = nlohmann::json::array(), re = nlohmann::json::array(), rd = nlohmann::json::array();
                for (int c = 0; c < G; ++c) {
                    const Vec3 w = in.wind.at(xs[a].get<double>(), ys[c].get<double>(), h);
                    rn.push_back(w.x); re.push_back(w.y); rd.push_back(w.z);
                }
                WN.push_back(rn); WE.push_back(re); WD.push_back(rd);
            }
            slices.push_back({{"alt_m", h}, {"north_m", xs}, {"east_m", ys}, {"W_N", WN}, {"W_E", WE}, {"W_D", WD}});
        }
        j["wind_field"] = {{"features", feats}, {"slices", slices}};
    }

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
