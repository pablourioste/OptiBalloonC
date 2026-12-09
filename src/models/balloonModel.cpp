#include "balloon/models/balloonModel.hpp"

#include <fstream>
#include <stdexcept>

namespace OB {

void BalloonModel::from_json(const nlohmann::json& j) {
    name        = j.value("name", name);
    description = j.value("description", description);
    level       = j.value("level", level);

    alt_min_m     = j.value("alt_min_m", alt_min_m);
    alt_max_m     = j.value("alt_max_m", alt_max_m);
    vz_max_mps    = j.value("vz_max_mps", vz_max_mps);
    energy_max_kj = j.value("energy_max_kj", energy_max_kj);

    p_avionics_kw       = j.value("p_avionics_kw", p_avionics_kw);
    c1_pump_kj_per_m    = j.value("c1_pump_kj_per_m", c1_pump_kj_per_m);
    c2_pump_kj_s_per_m2 = j.value("c2_pump_kj_s_per_m2", c2_pump_kj_s_per_m2);
    eps_vz_mps          = j.value("eps_vz_mps", eps_vz_mps);
    pump_power_max_kw   = j.value("pump_power_max_kw", pump_power_max_kw);

    wind_smooth_half_width_m = j.value("wind_smooth_half_width_m", wind_smooth_half_width_m);

    mass_kg    = j.value("mass_kg", mass_kg);
    volume_m3  = j.value("volume_m3", volume_m3);
    cd_area_m2 = j.value("cd_area_m2", cd_area_m2);

    if (!(alt_max_m > alt_min_m)) throw std::runtime_error("BalloonModel: alt_max_m must exceed alt_min_m");
    if (!(vz_max_mps > 0.0))      throw std::runtime_error("BalloonModel: vz_max_mps must be > 0");
    if (!(eps_vz_mps > 0.0))      throw std::runtime_error("BalloonModel: eps_vz_mps must be > 0");
    if (!(energy_max_kj > 0.0))   throw std::runtime_error("BalloonModel: energy_max_kj must be > 0");
    if (level != 1)               throw std::runtime_error("BalloonModel: only level 1 dynamics are implemented "
                                                           "(see docs/5.physics_and_atmosphere.md for Level 2)");
}

BalloonModel BalloonModel::load(const std::string& path) {
    std::ifstream f(path);
    if (!f.is_open()) throw std::runtime_error("Cannot open balloon model file: " + path);
    nlohmann::json j;
    try {
        f >> j;
    } catch (const nlohmann::json::parse_error& e) {
        throw std::runtime_error("JSON parse error in " + path + ": " + e.what());
    }
    BalloonModel b;
    b.from_json(j);
    return b;
}

} // namespace OB
