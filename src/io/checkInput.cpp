#include "balloon/io/checkInput.hpp"

#include <cmath>
#include <limits>
#include <sstream>

#include "balloon/constraints/polyGrid.hpp"

namespace OB {

bool directionInWindCone(const WindProfile& wind, double h_min, double h_max,
                         double dx, double dy, double step_m) {
    const double thD = std::atan2(dy, dx);
    std::vector<double> d;   // angle of each wind sample relative to A→B, in (−π, π]
    for (double h = h_min; h <= h_max + 1e-9; h += step_m) {
        const Vec3 w = wind.consultateWindAtAltitude(h);
        if (std::hypot(w.x, w.y) < 0.1) continue;
        double a = std::atan2(w.y, w.x) - thD;
        a = std::remainder(a, 2.0 * M_PI);
        if (std::abs(a) < 1e-3) return true;     // one layer blows straight to B
        d.push_back(a);
    }
    for (double a : d)
        for (double b : d)
            if (a < 0.0 && b > 0.0 && b - a < M_PI) return true;   // B between two winds (< 180° apart)
    return false;
}

InputCheck checkInput(const InputData& in, const BalloonModel& b, int N) {
    InputCheck r;
    auto err  = [&](const std::string& s) { r.errors.push_back(s); };
    auto warn = [&](const std::string& s) { r.warnings.push_back(s); };
    std::ostringstream o;

    const double h0 = in.start.coord_geo.alt;
    if (h0 < b.alt_min_m || h0 > b.alt_max_m) {
        o.str(""); o << "start altitude " << h0 << " m is outside the balloon envelope ["
                     << b.alt_min_m << ", " << b.alt_max_m << "] m";
        err(o.str());
    }
    if (in.end.coord_geo.alt) {
        const double hf = *in.end.coord_geo.alt;
        if (hf < b.alt_min_m || hf > b.alt_max_m) {
            o.str(""); o << "end altitude " << hf << " m is outside the balloon envelope";
            err(o.str());
        }
    }
    if (N < 5) err("N must be >= 5 (got " + std::to_string(N) + ")");
    if (in.E0_kj < 0.0 || in.E0_kj >= b.energy_max_kj) err("initial_energy_kj must be in [0, energy_max_kj)");

    // Wind samples inside the envelope.
    int inside = 0;
    for (const auto& p : in.wind.points())
        if (p.altitude_m >= b.alt_min_m && p.altitude_m <= b.alt_max_m) ++inside;
    for (const auto& f : in.wind.features()) {
        if (!(f.sigma_h > 0.0)) err("wind_features: thickness_m must be > 0");
        if (f.kind == WindFeature::Kind::Vortex && (!(f.radius_m > 0.0) || !std::isfinite(f.peak_mps)))
            err("wind_features: a vortex needs radius_m > 0 and a finite peak_speed_mps");
        if (f.kind == WindFeature::Kind::Gaussian && !(f.sigma_xy_m > 0.0)) err("wind_features: sigma_m must be > 0");
        if (f.h0 < b.alt_min_m - 3.0 * f.sigma_h || f.h0 > b.alt_max_m + 3.0 * f.sigma_h)
            warn("a wind feature sits (3 sigma_h) outside the balloon envelope: it has no effect");
    }
    if (in.wind.size() <= 1 && !in.wind.hasFeatures())
        err("atmospheric_wind is empty: a balloon without wind cannot move horizontally");
    else if (inside == 0)
        warn("no wind sample inside [alt_min_m, alt_max_m]: the wind there is an interpolation between far samples");

    // Reachability: A→B inside the cone of reachable winds.
    const double dx = in.end.coord_ned.x - in.start.coord_ned.x, dy = in.end.coord_ned.y - in.start.coord_ned.y;
    // The cone test only knows the 1-D profile: with 3-D features the wind also depends on the position,
    // so reachability cannot be decided from it and the check is skipped.
    if (in.wind.hasFeatures())
        warn("3-D wind features present: the A->B reachability cone check (1-D profile) is skipped");
    else if (std::hypot(dx, dy) > 1.0 && in.wind.size() > 1 &&
        !directionInWindCone(in.wind, b.alt_min_m, b.alt_max_m, dx, dy)) {
        err("target direction A->B is NOT inside the cone of the winds available in [alt_min_m, alt_max_m]: "
            "no altitude schedule can reach B (Infeasible_Problem_Detected guaranteed)");
    }

    // Hard volumes must not contain the boundary points.
    auto insideHard = [](const std::vector<VolumeDef>& vols, double x, double y, double z) {
        if (vols.empty()) return -1;
        const polyGrid g(vols);
        const auto& hss = g.getHalfSpaces();
        for (size_t j = 0; j < hss.size(); ++j) {
            if (vols[j].strictness < 1.0) continue;
            double m = -std::numeric_limits<double>::infinity();
            for (const auto& h : hss[j]) m = std::max(m, h.nx * x + h.ny * y + h.nz * z - h.d);
            if (m <= 0.0) return vols[j].id;
        }
        return -1;
    };
    const double z0 = in.start.coord_ned.z;
    if (int id = insideHard(in.NFZs, in.start.coord_ned.x, in.start.coord_ned.y, z0); id != -1)
        err("start point is inside hard NFZ id " + std::to_string(id));
    const double zf = in.end.coord_ned.z.value_or(z0);
    if (int id = insideHard(in.NFZs, in.end.coord_ned.x, in.end.coord_ned.y, zf); id != -1 && in.end.coord_ned.z)
        err("end point is inside hard NFZ id " + std::to_string(id));
    else if (id != -1)
        warn("end point (at the start altitude) is inside hard NFZ id " + std::to_string(id)
             + ": the final altitude must leave it");

    for (size_t i = 0; i < in.intermediate.strictness.size(); ++i)
        if (in.intermediate.strictness[i] == 1.0 && in.intermediate.coords_ned[i].z) {
            const double h = -*in.intermediate.coords_ned[i].z;
            if (h < b.alt_min_m || h > b.alt_max_m)
                err("hard waypoint " + std::to_string(i) + " altitude outside the balloon envelope");
        }
    return r;
}

} // namespace OB
