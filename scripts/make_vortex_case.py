#!/usr/bin/env python3
"""Generates cases/06_vortex_gyre_3d.json: a case with a REAL 3-D wind field (wind that depends on x, y and h).

Scenario: A and B are 80 km apart on the same parallel (B due east of A, both at 17 km). The background
wind (1-D profile) is a weak easterly of 2-4 m/s at every altitude, so a flight straight to B takes ~7 h.
A counter-clockwise gyre (cyclone) of R = 30 km and V = 25 m/s is centred between A and B at 21 km:
on its SOUTH flank the wind blows east at ~20 m/s, so the fast route is not the straight line but a
detour: climb into the gyre, ride its south flank (a U-shaped arc), and come down at B.

Positions are given in the local frame at A (north, east in km) and converted to lat/lon with the same
WGS84 formulas as src/models/geodetic.cpp (Newton on lat/lon), so the NED coordinates the program
recovers are exactly the intended ones (B lands at north = 0 exactly, no curvature offset).
"""
import json, math, sys

A_LAT, A_LON, A_ALT = 41.40, 2.16, 17000.0
WGS_A, WGS_E2 = 6378137.0, 0.00669437999014

def ecef(lat, lon, alt):
    p, l = math.radians(lat), math.radians(lon)
    n = WGS_A / math.sqrt(1.0 - WGS_E2 * math.sin(p) ** 2)
    return ((n + alt) * math.cos(p) * math.cos(l), (n + alt) * math.cos(p) * math.sin(l),
            (n * (1.0 - WGS_E2) + alt) * math.sin(p))

def ned(lat, lon, alt):
    """North, east [m] of (lat, lon, alt) w.r.t. A (same projection as GeoUtils::geodeticToNed)."""
    x0, y0, z0 = ecef(A_LAT, A_LON, A_ALT)
    x1, y1, z1 = ecef(lat, lon, alt)
    dx, dy, dz = x1 - x0, y1 - y0, z1 - z0
    p, l = math.radians(A_LAT), math.radians(A_LON)
    n = -math.sin(p) * math.cos(l) * dx - math.sin(p) * math.sin(l) * dy + math.cos(p) * dz
    e = -math.sin(l) * dx + math.cos(l) * dy
    return n, e

def geo(n_km, e_km, alt=A_ALT):
    """lat/lon whose NED is exactly (n_km, e_km) from A (2-D Newton with finite differences)."""
    lat = A_LAT + n_km / 111.2
    lon = A_LON + e_km / (111.32 * math.cos(math.radians(A_LAT)))
    for _ in range(20):
        n, e = ned(lat, lon, alt)
        rn, re = n_km * 1e3 - n, e_km * 1e3 - e
        if abs(rn) < 1e-4 and abs(re) < 1e-4:
            break
        h = 1e-6
        n1, e1 = ned(lat + h, lon, alt)
        n2, e2 = ned(lat, lon + h, alt)
        J = [[(n1 - n) / h, (n2 - n) / h], [(e1 - e) / h, (e2 - e) / h]]
        det = J[0][0] * J[1][1] - J[0][1] * J[1][0]
        lat += (rn * J[1][1] - re * J[0][1]) / det
        lon += (J[0][0] * re - J[1][0] * rn) / det
    return lat, lon

B_NORTH_KM, B_EAST_KM = 0.0, 80.0
CENTRE_KM = (0.0, 40.0)          # gyre centre: halfway between A and B
background = [(16000, 2.0), (17000, 3.0), (19000, 3.0), (21000, 4.0), (22500, 4.0), (25000, 3.0)]   # easterly [m/s]

b_lat, b_lon = geo(B_NORTH_KM, B_EAST_KM)
c_lat, c_lon = geo(*CENTRE_KM)
case = {
    "case_name": "06_vortex_gyre_3d",
    "description": "Viento 3-D: fondo debil del Este (2-4 m/s, 1-D) + un giro ciclonico (antihorario) de R=30 km y "
                   "V=25 m/s a 21 km centrado entre A y B. En su flanco SUR el viento sopla al Este a ~20 m/s: la ruta "
                   "rapida no es la recta, sino subir al giro, rodear su flanco sur (arco en U) y bajar en B. "
                   "Compara con --no_wind_features (solo el fondo 1-D).",
    "model_name": "loon_superpressure",
    "N": 120,
    "control_time_fuel": 0.0,
    "beta_control": 0.5,
    "beta_state": 0.0,
    "boundaries": {
        "start": {"coord": {"lat": A_LAT, "lon": A_LON, "alt": A_ALT}},
        "end":   {"coord": {"lat": round(b_lat, 12), "lon": round(b_lon, 12), "alt": A_ALT}},
    },
    "atmospheric_wind": [{"alt": float(h), "wind_speed": [0.0, v, 0.0]} for h, v in background],
    "wind_features": [
        {"type": "vortex", "lat": round(c_lat, 12), "lon": round(c_lon, 12), "alt": 21000.0,
         "thickness_m": 1500.0, "radius_m": 30000.0, "peak_speed_mps": 25.0, "rotation": "ccw"},
    ],
    "constraints_def": {"intermediate_points": [], "NFZ": [], "Geo": []},
}
out = sys.argv[1] if len(sys.argv) > 1 else "cases/06_vortex_gyre_3d.json"
json.dump(case, open(out, "w"), indent=2, ensure_ascii=False)
print("wrote", out, "| B =", case["boundaries"]["end"]["coord"], "| centre =", (round(c_lat, 6), round(c_lon, 6)))
