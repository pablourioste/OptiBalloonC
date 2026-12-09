#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  InputData — mission description read from input.json
//
//  Clean balloon version of OptiFlightC/include/mms/inputData.hpp. Kept:
//  geodetic reference, start/end points, intermediate waypoints, NFZ / GEO
//  volumes, the atmospheric wind profile and the α/β cost knobs. Removed:
//  attitudes, angular speeds, orbit, fuel/mass bookkeeping, DEM, coverage.
//
//  Conventions (identical to OptiFlightC):
//    * Local NED frame centred on the START point (lat, lon of boundaries.start).
//    * The vertical NED coordinate is the ABSOLUTE altitude: z = −h_MSL
//      (GeoUtils::geodeticToNed returns down = −alt), so h = −z everywhere.
//    * Wind samples are NED vectors [W_N, W_E, W_D] in m/s at an altitude in m MSL.
// ─────────────────────────────────────────────────────────────────────────────
#include <optional>
#include <string>
#include <vector>

#include "balloon/models/windParametrization.hpp"
#include "balloon/utils/geoUtils.hpp"
#include "balloon/utils/mathUtils.hpp"

namespace OB {

// Horizontal position with an optional altitude (waypoints, end point).
struct OptionalAltitude {
    double x;
    double y;
    std::optional<double> z;

    OptionalAltitude(const Vec3& v) : x(v.x), y(v.y), z(v.z) {}
    OptionalAltitude(double x_ = 0.0, double y_ = 0.0, std::optional<double> z_ = std::nullopt)
        : x(x_), y(y_), z(z_) {}
};

struct OptionalGeodeticPoint {
    double lat = 0.0;
    double lon = 0.0;
    std::optional<double> alt;

    GeodeticPoint resolve(double default_alt = 0.0) const { return {lat, lon, alt.value_or(default_alt)}; }
};

// Intermediate waypoints (same layout as OptiFlightC, position rows only).
struct Intermediate {
    std::vector<double>                strictness;   // 1 → hard (WpPosBlock), (0,1) → soft cost, 0 → ignored
    std::vector<OptionalGeodeticPoint> coords_geo;
    std::vector<OptionalAltitude>      coords_ned;
    std::vector<double>                s_warmstart;  // optional initial s ∈ [0,1] per waypoint
};

// Convex polyhedron (NFZ or GEO). Vertices in [lat, lon, alt]; converted to NED.
struct VolumeDef {
    int                        id = -1;
    std::string                type;
    double                     strictness = 1.0;
    std::vector<Vec3>          vertices_ned;
    std::vector<GeodeticPoint> vertices_geo;
};

struct StartPoint {
    GeodeticPoint coord_geo{};
    Vec3          coord_ned;
};

struct EndPoint {
    OptionalGeodeticPoint coord_geo;            // alt == nullopt → final altitude free
    OptionalAltitude      coord_ned;
};

struct InputData {
    std::string case_name   = "unnamed";
    std::string description;
    std::string model_name  = "loon_superpressure";   // → data/<model_name>.json

    GeodeticPoint ref_geo{};                          // NED origin (= start point)
    StartPoint    start;
    EndPoint      end;
    Intermediate  intermediate;
    std::vector<VolumeDef> NFZs;
    std::vector<VolumeDef> GEO;

    int    N = 0;                                     // 0 → settings.discretization.N_default
    double control_time_fuel = 0.0;                   // α ∈ [0,1]: 0 min-time, 1 min-energy
    double beta_control      = 0.5;                   // β_u ∈ [0,1]
    double beta_state        = 0.0;                   // β_x ∈ [0,1]
    double E0_kj             = 0.0;                   // initial accumulated energy [kJ]

    std::optional<double> tf_min_s, tf_max_s;         // optional explicit bounds on t_f [s]

    WindProfile wind;                                 // C∞ piecewise-linear profile
};

// input.json → InputData (geodetic values only). Throws std::runtime_error.
void readInput(const std::string& path, InputData& in);

// Geodetic → local NED for every point / volume of the mission.
void transformInputDataToNed(InputData& in, bool verbose = true);

} // namespace OB
