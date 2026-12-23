#!/usr/bin/env python3
"""Generates cases/05_nfz_maze_ascent.json (maze of NFZ prisms on an ascending staircase flight).
Boxes are given in km of a local frame at A (north, east, altitude) and converted to lat/lon
approximately (the program converts back to exact NED itself)."""
import json, math, sys

LAT0, LON0 = 41.40, 2.16
KM_LAT = 111.2
KM_LON = 111.32 * math.cos(math.radians(LAT0))

def geo(n_km, e_km, alt_m):
    return [round(LAT0 + n_km / KM_LAT, 6), round(LON0 + e_km / KM_LON, 6), alt_m]

def box(i, n0, n1, e0, e1, h0, h1):
    low = [geo(n0, e0, h0), geo(n0, e1, h0), geo(n1, e1, h0), geo(n1, e0, h0)]
    up = [geo(n0, e0, h1), geo(n0, e1, h1), geo(n1, e1, h1), geo(n1, e0, h1)]
    return {"id": i, "type": "prism", "strictness": 1.0, "vertices": low + up}

# wind staircase: East / North / East / North, 1 km thick plateaus
E, Nn = [0.0, 14.0, 0.0], [14.0, 0.0, 0.0]
wind = [(16000, E), (17000, E), (18000, Nn), (19000, Nn), (20000, E), (21000, E),
        (22000, Nn), (23000, Nn), (24000, [-4.0, -4.0, 0.0]), (25000, [-4.0, -4.0, 0.0])]

walls = [  # (north0, north1, east0, east1, alt0, alt1)  km, km, m
    (-8, 14, 20, 25, 15000, 18300),    # W1: blocks the first East leg
    (30, 35, -5, 45, 17800, 20100),    # W2: blocks the first North leg
    (-5, 60, 38, 43, 19800, 21800),    # W3: blocks the second East leg
    (38, 44, 15, 70, 21700, 25000),    # W4: ceiling over the last North leg
]
case = {
    "case_name": "05_nfz_maze_ascent",
    "description": "Ascending maze: a staircase of East/North/East/North winds (16-23 km) and 4 prismatic NFZs that force "
                   "the balloon to change layer early. It starts at 16.5 km and arrives at 22.5 km.",
    "model_name": "loon_superpressure",
    "N": 120,
    "control_time_fuel": 0.0,
    "beta_control": 0.5,
    "beta_state": 0.0,
    "boundaries": {
        "start": {"coord": {"lat": LAT0, "lon": LON0, "alt": 16500.0}},
        "end":   {"coord": {"lat": round(LAT0 + 55 / KM_LAT, 6), "lon": round(LON0 + 50 / KM_LON, 6), "alt": 22500.0}},
    },
    "atmospheric_wind": [{"alt": float(h), "wind_speed": w} for h, w in wind],
    "constraints_def": {"intermediate_points": [], "NFZ": [box(i + 1, *w) for i, w in enumerate(walls)], "Geo": []},
}
out = sys.argv[1] if len(sys.argv) > 1 else "cases/05_nfz_maze_ascent.json"
json.dump(case, open(out, "w"), indent=2, ensure_ascii=False)
print("wrote", out)
