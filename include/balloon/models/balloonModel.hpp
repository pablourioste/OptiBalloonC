#pragma once
// ─────────────────────────────────────────────────────────────────────────────
//  BalloonModel — physical parameters of the vehicle (data/<model_name>.json)
//
//  Plays the role of the base optimiser's Aircraft (data/<aircraft>.json): the use case
//  reads limits and coefficients from it, the dynamics read coefficients from it.
//
//  Level 1 (implemented, default): kinematic-energetic superpressure balloon with
//  a ballonet pump. Only the fields marked [L1] are used by the optimiser.
//  Level 2 (documented extension, docs/5.physics_and_atmosphere.md): vertical
//  dynamics with buoyancy and drag — the fields marked [L2] are already parsed
//  so that a reader can switch the dynamics without touching the I/O.
//
//  Units: SI with energy in kJ and power in kW (kJ/s), so that
//      Ė [kW] = P_avionics [kW] + c1 [kJ/m]·√(v_z² + ε²) [m/s] + c2 [kJ·s/m²]·v_z² [m²/s²]
//  is dimensionally consistent and E is in kJ.
// ─────────────────────────────────────────────────────────────────────────────
#include <string>

#include <nlohmann/json.hpp>

namespace OB {

struct BalloonModel {
    std::string name        = "unnamed";
    std::string description;
    int         level       = 1;          // dynamics fidelity (only 1 is implemented)

    // ── Envelope / limits [L1] ──────────────────────────────────────────────
    double alt_min_m     = 16000.0;      // lowest pressure altitude the envelope tolerates [m MSL]
    double alt_max_m     = 25000.0;      // float ceiling (superpressure limit)            [m MSL]
    double vz_max_mps    = 1.5;          // max commanded vertical speed |v_z|             [m/s]
    double energy_max_kj = 50000.0;      // usable battery energy                          [kJ]

    // ── Energy model [L1] ───────────────────────────────────────────────────
    double p_avionics_kw       = 0.05;   // constant hotel load (avionics, radio)          [kW]
    double c1_pump_kj_per_m    = 0.8;    // pump energy per metre of altitude change       [kJ/m]
    double c2_pump_kj_s_per_m2 = 0.5;    // quadratic (fast-pumping) loss coefficient      [kJ·s/m²]
    double eps_vz_mps          = 0.05;   // ε of √(v_z²+ε²) ≈ |v_z| (C∞ smoothing)         [m/s]
    double pump_power_max_kw   = 0.0;    // pump power limit (PointwiseADBlock); ≤ 0 → off [kW]

    // ── Wind model [L1] ─────────────────────────────────────────────────────
    double wind_smooth_half_width_m = 150.0;   // δ of the C∞ knots of the wind profile [m]

    // ── Level-2 data (parsed, not used by the Level-1 dynamics) [L2] ─────────
    double mass_kg     = 75.0;           // total system mass (envelope + payload + gas)   [kg]
    double volume_m3   = 1900.0;         // envelope volume at float                       [m³]
    double cd_area_m2  = 6.0;            // vertical drag area C_D·A                       [m²]

    void from_json(const nlohmann::json& j);
    static BalloonModel load(const std::string& path);   // throws std::runtime_error
};

} // namespace OB
