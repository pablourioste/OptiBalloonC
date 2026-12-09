#include "balloon/models/windParametrization.hpp"

#include <algorithm>
#include <cmath>

namespace OB {

namespace {
    // Two altitudes are considered the same sample below this gap [m].
    constexpr double kAltitudeEps = 1e-6;
}

void WindProfile::build(std::vector<WindDataPoint> raw_points, bool add_ground_anchor)
{
    points_ = std::move(raw_points);

    // 1. Sort ascending by altitude.
    std::sort(points_.begin(), points_.end(),
              [](const WindDataPoint& a, const WindDataPoint& b) {
                  return a.altitude_m < b.altitude_m;
              });

    // 2. De-duplicate samples that share an altitude. The last one wins, mirroring
    //    a simple "latest override" rule; checkInput flags conflicting duplicates.
    points_.erase(
        std::unique(points_.begin(), points_.end(),
                    [](const WindDataPoint& a, const WindDataPoint& b) {
                        return std::abs(a.altitude_m - b.altitude_m) <= kAltitudeEps;
                    }),
        points_.end());

    // 3. Ground anchor: unless the user pinned the ground (a sample at = 0 m MSL),
    //    default the ground wind to zero at sea level.
    if (add_ground_anchor) {
        const bool has_ground =
            !points_.empty() && std::abs(points_.front().altitude_m) <= kAltitudeEps;
        if (!has_ground) {
            points_.insert(points_.begin(), WindDataPoint{0.0, Vec3{0.0, 0.0, 0.0}});
        }
    }
}

Vec3 WindProfile::consultateWindAtAltitude(double altitude_msl_m) const
{
    if (points_.empty()) return Vec3{0.0, 0.0, 0.0};
    const auto w = evalSmoothWindProfile<double>(altitude_msl_m, points_, half_width_m_);
    return Vec3{w[0], w[1], w[2]};
}

} // namespace OB
