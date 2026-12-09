// ─────────────────────────────────────────────────────────────────────────────
//  readInput / transformInputDataToNed — input.json → InputData
//  (clean balloon version of the parser in OptiFlightC/include/mms/inputData.hpp)
// ─────────────────────────────────────────────────────────────────────────────
#include "balloon/io/inputData.hpp"

#include <algorithm>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

#include <nlohmann/json.hpp>

namespace OB {

namespace {

std::optional<double> optNumber(const nlohmann::json& j, const char* key) {
    if (!j.contains(key) || j[key].is_null()) return std::nullopt;
    return j[key].get<double>();
}

GeodeticPoint vertex(const nlohmann::json& v) {
    if (!v.is_array() || v.size() < 3) throw std::runtime_error("volume vertex must be [lat, lon, alt]");
    return {v[0].get<double>(), v[1].get<double>(), v[2].get<double>()};
}

std::vector<VolumeDef> readVolumes(const nlohmann::json& arr) {
    std::vector<VolumeDef> out;
    if (!arr.is_array()) return out;
    for (const auto& vj : arr) {
        VolumeDef v;
        v.id         = vj.value("id", -1);
        v.type       = vj.value("type", "polyhedron");
        v.strictness = std::clamp(vj.value("strictness", 1.0), 0.0, 1.0);
        for (const auto& p : vj.at("vertices")) v.vertices_geo.push_back(vertex(p));
        if (v.vertices_geo.size() < 4)
            throw std::runtime_error("volume id " + std::to_string(v.id) + ": a 3-D polyhedron needs >= 4 vertices");
        out.push_back(std::move(v));
    }
    return out;
}

} // namespace

void readInput(const std::string& path, InputData& in) {
    std::ifstream file(path);
    if (!file.is_open()) throw std::runtime_error("Cannot open the file: " + path);
    nlohmann::json j;
    try {
        file >> j;
    } catch (const nlohmann::json::parse_error& e) {
        throw std::runtime_error("JSON parse error in " + path + ": " + e.what());
    }

    // 1. General
    in.case_name   = j.value("case_name", in.case_name);
    in.description = j.value("description", std::string());
    in.model_name  = j.value("model_name", in.model_name);
    if (j.contains("N") && j["N"].is_number_integer()) in.N = j["N"].get<int>();

    // 2. Cost knobs (same names and clamping as OptiFlightC)
    in.control_time_fuel = std::clamp(j.value("control_time_fuel", 0.0), 0.0, 1.0);
    in.beta_control      = std::clamp(j.value("beta_control", in.beta_control), 0.0, 1.0);
    in.beta_state        = std::clamp(j.value("beta_state", in.beta_state), 0.0, 1.0);
    in.E0_kj             = j.value("initial_energy_kj", 0.0);

    if (j.contains("time_bounds_s")) {
        const auto& tb = j["time_bounds_s"];
        in.tf_min_s = optNumber(tb, "tf_min");
        in.tf_max_s = optNumber(tb, "tf_max");
    }

    // 3. Boundaries: start fully specified, end altitude optional (null → free).
    const auto& b  = j.at("boundaries");
    const auto& sc = b.at("start").at("coord");
    in.start.coord_geo = {sc.at("lat").get<double>(), sc.at("lon").get<double>(), sc.at("alt").get<double>()};
    in.ref_geo = in.start.coord_geo;

    const auto& ec = b.at("end").at("coord");
    in.end.coord_geo.lat = ec.at("lat").get<double>();
    in.end.coord_geo.lon = ec.at("lon").get<double>();
    in.end.coord_geo.alt = optNumber(ec, "alt");

    // 4. Atmospheric wind profile: [{ "alt": m MSL, "wind_speed": [W_N, W_E, W_D] }, …]
    std::vector<WindDataPoint> pts;
    if (j.contains("atmospheric_wind") && j["atmospheric_wind"].is_array()) {
        for (const auto& wj : j["atmospheric_wind"]) {
            WindDataPoint p;
            p.altitude_m = wj.at("alt").get<double>();
            const auto& w = wj.at("wind_speed");
            if (!w.is_array() || w.size() < 3) throw std::runtime_error("wind_speed must be [W_N, W_E, W_D]");
            p.wind_speed = {w[0].get<double>(), w[1].get<double>(), w[2].get<double>()};
            pts.push_back(p);
        }
    }
    in.wind.build(pts);   // sorted, de-duplicated, ground anchor (0 m → 0 m/s) added

    // 4b. Optional 3-D wind features (localised vortices / jets on top of the profile):
    //   { "type": "vortex",   "lat", "lon", "alt", "thickness_m", "radius_m", "peak_speed_mps", "rotation": "ccw"|"cw" }
    //   { "type": "gaussian", "lat", "lon", "alt", "thickness_m", "sigma_m",  "wind_speed": [W_N, W_E, W_D] }
    std::vector<WindFeature> feats;
    if (j.contains("wind_features") && j["wind_features"].is_array()) {
        for (const auto& fj : j["wind_features"]) {
            WindFeature f;
            const std::string type = fj.value("type", std::string("vortex"));
            f.lat     = fj.at("lat").get<double>();
            f.lon     = fj.at("lon").get<double>();
            f.h0      = fj.at("alt").get<double>();
            f.sigma_h = fj.value("thickness_m", 1000.0);
            if (type == "vortex") {
                f.kind     = WindFeature::Kind::Vortex;
                f.radius_m = fj.at("radius_m").get<double>();
                f.peak_mps = fj.at("peak_speed_mps").get<double>();
                const std::string rot = fj.value("rotation", std::string("ccw"));
                if (rot != "ccw" && rot != "cw") throw std::runtime_error("wind_features: rotation must be \"ccw\" or \"cw\"");
                f.sense = rot == "ccw" ? +1 : -1;
            } else if (type == "gaussian") {
                f.kind       = WindFeature::Kind::Gaussian;
                f.sigma_xy_m = fj.at("sigma_m").get<double>();
                const auto& w = fj.at("wind_speed");
                if (!w.is_array() || w.size() < 3) throw std::runtime_error("wind_features: wind_speed must be [W_N, W_E, W_D]");
                f.amp = {w[0].get<double>(), w[1].get<double>(), w[2].get<double>()};
            } else {
                throw std::runtime_error("wind_features: unknown type \"" + type + "\" (vortex | gaussian)");
            }
            feats.push_back(f);
        }
    }
    in.wind.setFeatures(std::move(feats));

    // 5. Constraints: intermediate points, NFZ, Geo (same keys as OptiFlightC)
    if (j.contains("constraints_def")) {
        const auto& c = j["constraints_def"];
        if (c.contains("intermediate_points") && c["intermediate_points"].is_array()) {
            for (const auto& wj : c["intermediate_points"]) {
                const auto& co = wj.at("coord");
                in.intermediate.coords_geo.push_back({co.at("lat").get<double>(), co.at("lon").get<double>(),
                                                      optNumber(co, "alt")});
                in.intermediate.strictness.push_back(std::clamp(wj.value("strictness", 1.0), 0.0, 1.0));
                if (wj.contains("s_guess")) in.intermediate.s_warmstart.push_back(wj["s_guess"].get<double>());
            }
            if (in.intermediate.s_warmstart.size() != in.intermediate.coords_geo.size())
                in.intermediate.s_warmstart.clear();
        }
        if (c.contains("NFZ")) in.NFZs = readVolumes(c["NFZ"]);
        if (c.contains("Geo")) in.GEO  = readVolumes(c["Geo"]);
    }
}

void transformInputDataToNed(InputData& in, bool verbose) {
    in.start.coord_ned = GeoUtils::geodeticToNed(in.ref_geo, in.start.coord_geo);

    const LocalNED e = GeoUtils::geodeticToNed(in.ref_geo, in.end.coord_geo.resolve(in.start.coord_geo.alt));
    in.end.coord_ned = OptionalAltitude(e.north, e.east,
                                        in.end.coord_geo.alt ? std::optional<double>(e.down) : std::nullopt);

    in.intermediate.coords_ned.clear();
    for (const auto& ogp : in.intermediate.coords_geo) {
        const LocalNED ln = GeoUtils::geodeticToNed(in.ref_geo, ogp.resolve(in.start.coord_geo.alt));
        in.intermediate.coords_ned.emplace_back(ln.north, ln.east,
                                                ogp.alt ? std::optional<double>(ln.down) : std::nullopt);
    }

    auto convert = [&](std::vector<VolumeDef>& vols) {
        for (auto& v : vols) {
            v.vertices_ned.clear();
            for (const auto& g : v.vertices_geo) v.vertices_ned.push_back(Vec3(GeoUtils::geodeticToNed(in.ref_geo, g)));
        }
    };
    convert(in.NFZs);
    convert(in.GEO);

    for (auto& f : in.wind.mutableFeatures()) {   // 3-D wind features: centre → local NED
        const LocalNED c = GeoUtils::geodeticToNed(in.ref_geo, GeodeticPoint{f.lat, f.lon, in.start.coord_geo.alt});
        f.xc = c.north; f.yc = c.east;
    }

    if (!verbose) return;
    std::cout << std::fixed
              << "   ------------------------------------------------------------------------------\n"
              << "   POINT  |   LAT [deg]  |   LON [deg]  |  ALT [m]  ||  NORTH [m]  |   EAST [m]\n"
              << "   -------|--------------|--------------|-----------||-------------|------------\n";
    auto row = [](const char* name, double lat, double lon, std::optional<double> alt, double n, double e) {
        std::cout << "   " << std::left << std::setw(6) << name << std::right << " | "
                  << std::setprecision(6) << std::setw(12) << lat << " | " << std::setw(12) << lon << " | "
                  << std::setprecision(1) << std::setw(9);
        if (alt) std::cout << *alt; else std::cout << "free";
        std::cout << " || " << std::setw(11) << n << " | " << std::setw(10) << e << "\n";
    };
    row("START", in.start.coord_geo.lat, in.start.coord_geo.lon, in.start.coord_geo.alt,
        in.start.coord_ned.x, in.start.coord_ned.y);
    row("END", in.end.coord_geo.lat, in.end.coord_geo.lon, in.end.coord_geo.alt,
        in.end.coord_ned.x, in.end.coord_ned.y);
    std::cout << "   ------------------------------------------------------------------------------\n"
              << "   - Waypoints: " << in.intermediate.coords_ned.size() << " | NFZs: " << in.NFZs.size()
              << " | GEOs: " << in.GEO.size() << " | wind samples: " << in.wind.size()
              << " | 3-D wind features: " << in.wind.features().size()
              << " (incl. ground anchor)\n";
    std::cout.unsetf(std::ios::fixed);
    std::cout << std::setprecision(6);
}

} // namespace OB
