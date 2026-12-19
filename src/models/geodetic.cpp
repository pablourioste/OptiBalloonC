#include "balloon/utils/geoUtils.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <fstream>
#include <filesystem>

// Helper: Geodetic to ECEF (Base calculation)
void GeoUtils::toECEF(const GeodeticPoint& p, double& x, double& y, double& z) {
    double phi = deg2rad(p.lat);
    double lam = deg2rad(p.lon);
    double s_phi = std::sin(phi);
    double c_phi = std::cos(phi);
    double s_lam = std::sin(lam);
    double c_lam = std::cos(lam);

    double N = WGS84_A / std::sqrt(1.0 - E2 * s_phi * s_phi);
    x = (N + p.alt) * c_phi * c_lam;
    y = (N + p.alt) * c_phi * s_lam;
    z = (N * (1.0 - E2) + p.alt) * s_phi;
}

// --- 1. NED to Geodetic (Only one point) ---
GeodeticPoint GeoUtils::nedToGeodetic(const GeodeticPoint& ref, const LocalNED& pos) {
    // STEP 1: Origin to ECEF
    double x_ref, y_ref, z_ref;
    toECEF(ref, x_ref, y_ref, z_ref);

    // STEP 2: Build rotation vectors
    double phi_ref = deg2rad(ref.lat);
    double lam_ref = deg2rad(ref.lon);
    double s_phi = std::sin(phi_ref); double c_phi = std::cos(phi_ref);
    double s_lam = std::sin(lam_ref); double c_lam = std::cos(lam_ref);

    // Altitude correction (this is made because for long distances it is not accurate to consider flat earth approximation)
    double d_horiz = std::sqrt(pos.north*pos.north + pos.east*pos.east);
    double N_local = WGS84_A / std::sqrt(1.0-E2* s_phi*s_phi);
    double theta = d_horiz / N_local;
    double h_corr = N_local * (1.0-std::cos(theta));
    double corrected_down = pos.down + h_corr;

    // ECEF = Origin + R * [N; E; D]  where R = [vec_n, vec_e, -vec_u]
    double dx = (-s_phi * c_lam) * pos.north + (-s_lam) * pos.east + (-c_phi * c_lam) * corrected_down;
    double dy = (-s_phi * s_lam) * pos.north + (c_lam) * pos.east + (-c_phi * s_lam) * corrected_down;
    double dz = (c_phi) * pos.north + 0.0 * pos.east + (-s_phi) * corrected_down;

    double x_i = x_ref + dx;
    double y_i = y_ref + dy;
    double z_i = z_ref + dz;

    // STEP 3: ECEF to geodetic (iterative algorithm)
    double lambda_i = std::atan2(y_i, x_i);
    double p = std::sqrt(x_i * x_i + y_i * y_i);
    double phi_i = std::atan2(z_i / p, 1.0 - E2); // Initialization
    
    double h_i = 0.0;
    double diff = 1.0;
    int iter = 0;

    while (diff > 1e-12 && iter < 100) {
        double phi_ant = phi_i;
        double sin_p = std::sin(phi_ant);
        double N_i = WGS84_A / std::sqrt(1.0 - E2 * sin_p * sin_p);
        
        h_i = (p / std::cos(phi_ant)) - N_i;
        double termino = N_i / (N_i + h_i);
        phi_i = std::atan2(z_i / p, 1.0 - termino * E2);
        
        diff = std::abs(phi_i - phi_ant);
        iter++;
    }
    double absoulte_alt=-pos.down;
    return {rad2deg(phi_i), rad2deg(lambda_i), absoulte_alt};
}

// --- 2. Geodetic coordinates to NED coordinates ---
LocalNED GeoUtils::geodeticToNed(const GeodeticPoint& ref, const GeodeticPoint& target) {
    double x_ref, y_ref, z_ref, x_tg, y_tg, z_tg;
    toECEF(ref, x_ref, y_ref, z_ref);
    toECEF(target, x_tg, y_tg, z_tg);

    double dx = x_tg - x_ref;
    double dy = y_tg - y_ref;
    double dz = z_tg - z_ref;

    double phi = deg2rad(ref.lat);
    double lam = deg2rad(ref.lon);
    double s_phi = std::sin(phi); double c_phi = std::cos(phi);
    double s_lam = std::sin(lam); double c_lam = std::cos(lam);

    // NED projection
    double n = -s_phi * c_lam * dx - s_phi * s_lam * dy + c_phi * dz;
    double e = -s_lam * dx + c_lam * dy;
    double d = -c_phi * c_lam * dx - c_phi * s_lam * dy - s_phi * dz;

    // the base optimiser convention: the vertical NED coordinate is the ABSOLUTE
    // altitude (z = −alt MSL); the Earth-curvature drop d of the target below
    // the local tangent plane is deliberately not used (absolute altitudes are
    // what the wind profile, the ISA model and the bounds are written in).
    (void)d;
    double z_alt=-target.alt;

    return {n, e, z_alt};
}

// --- 3. Vectorization of code (Batch processing) ---
std::vector<LocalNED> GeoUtils::geodeticToNed(const GeodeticPoint& ref, const std::vector<GeodeticPoint>& targets) {
    std::vector<LocalNED> results;
    results.reserve(targets.size());
    for (const auto& t : targets) {
        results.push_back(geodeticToNed(ref, t));
    }
    return results;
}

std::vector<GeodeticPoint> GeoUtils::nedToGeodetic(const GeodeticPoint& ref, const std::vector<LocalNED>& positions) {
    std::vector<GeodeticPoint> results;
    results.reserve(positions.size());
    for (const auto& p : positions) {
        results.push_back(nedToGeodetic(ref, p));
    }
    return results;
}


void GeoUtils::saveGeodeticToCSV(const std::vector<GeodeticPoint>& waypoints, const std::string& folder, const std::string& filename) {
    
    if (!std::filesystem::exists(folder)) {
        std::filesystem::create_directories(folder);
    }

    std::string fullPath = folder + "/" + filename;
    std::ofstream file(fullPath);

    if (!file.is_open()) {
        throw std::runtime_error("File could not be created " + fullPath);
    }

    file << "lat,lon,alt" << std::endl;

    file << std::fixed << std::setprecision(8);


    for (const auto& wp : waypoints) {
        file << wp.lat << "," << wp.lon << "," << wp.alt << std::endl;
    }

    file.close();
    std::cout << "Successfully saved " << waypoints.size() << " geodetic points to: " << fullPath << std::endl;
}