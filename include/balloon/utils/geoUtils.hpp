#ifndef GEO_UTILS_HPP
#define GEO_UTILS_HPP

#include <cmath>
#include <vector>
#include <string>

struct GeodeticPoint {
    double lat; // Degrees
    double lon; // Degrees
    double alt; // Meters
};

struct LocalNED {
    double north;
    double east;
    double down;
};

class GeoUtils {
public:
    static constexpr double PI = 3.14159265358979323846;
    static constexpr double WGS84_A = 6378137.0;
    static constexpr double WGS84_F = 1.0 / 298.257223563;
    static constexpr double E2 = 2.0 * WGS84_F - WGS84_F * WGS84_F;

    static double deg2rad(double deg) { return deg * PI / 180.0; }
    static double rad2deg(double rad) { return rad * 180.0 / PI; }

    // Single point transformations
    static GeodeticPoint nedToGeodetic(const GeodeticPoint& ref, const LocalNED& pos);
    static LocalNED geodeticToNed(const GeodeticPoint& ref, const GeodeticPoint& target);

    // Vector transformations (Batch processing)
    static std::vector<GeodeticPoint> nedToGeodetic(const GeodeticPoint& ref, const std::vector<LocalNED>& positions);
    static std::vector<LocalNED> geodeticToNed(const GeodeticPoint& ref, const std::vector<GeodeticPoint>& targets);

    // Save to CSV
    static void saveGeodeticToCSV(const std::vector<GeodeticPoint>& waypoints, const std::string& folder, const std::string& filename);

private:
    static void toECEF(const GeodeticPoint& p, double& x, double& y, double& z);
};

#endif