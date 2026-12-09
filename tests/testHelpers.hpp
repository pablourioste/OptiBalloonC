#pragma once
// Shared mission loader for the tests: same steps as src/main.cpp.
#include <memory>
#include <optional>
#include <string>

#include "testFramework.hpp"
#include "balloon/io/inputData.hpp"
#include "balloon/io/settings.hpp"
#include "balloon/models/balloonModel.hpp"

namespace obtest {

struct Mission {
    OB::BalloonModel balloon;
    OB::InputData    in;
    OB::Settings     settings;
};

// Loads cases/<file> + cases/settings.json + data/<model>.json, converts to NED.
inline std::unique_ptr<Mission> loadMission(const std::string& case_file,
                                            std::optional<double> alpha = std::nullopt) {
    auto m = std::make_unique<Mission>();
    m->settings = OB::readSettings(repoPath("cases/settings.json"), false);
    OB::readInput(repoPath("cases/" + case_file), m->in);
    if (alpha) m->in.control_time_fuel = *alpha;
    m->balloon = OB::BalloonModel::load(repoPath("data/" + m->in.model_name + ".json"));
    m->in.wind.setHalfWidth(m->balloon.wind_smooth_half_width_m);
    OB::transformInputDataToNed(m->in, false);
    return m;
}

} // namespace obtest
