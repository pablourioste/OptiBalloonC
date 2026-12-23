#!/usr/bin/env python3
"""
OptiBalloonC — 3-D visualisation of an optimised stratospheric-balloon trajectory.

Reads the files written by ./build/optiballoon (``trajectory.json``) and draws:

  * the 3-D trajectory (East, North, altitude) coloured by altitude or by power,
  * the wind layers as arrows (one arrow fan per wind knot inside the flown band); with a 3-D wind
    field ("wind_features" in the case) the horizontal field at the altitude of each feature instead
    (arrow length and shade ∝ |W|), plus the gyre radius ring,
  * hard NFZ polyhedra in red (Geo containment volumes in green),
  * 2-D panels: h(t) over the wind bands, climb rate −v_z(t), E(t) and the plan view.
    (v_z is the NED control, positive DOWN; the panel shows ḣ_cmd = −v_z, positive up.)

``--compare dir1 dir2 ...`` overlays several runs (typically the α sweep of
case 02) and adds the Pareto plot t_f ↔ E_f.

Back-ends: plotly (interactive ``trajectory_3d.html``) and, when plotly is not
installed or ``--backend matplotlib`` is given, matplotlib (``trajectory_3d.png``).

    python3 viz/plot_balloon_3d.py results/case01
    python3 viz/plot_balloon_3d.py results/case03 --color power
    python3 viz/plot_balloon_3d.py --compare results/case02_a0 results/case02_a0.5 results/case02_a1
"""
from __future__ import annotations

import argparse
import json
import math
import sys
from pathlib import Path

import numpy as np

# ── palette (validated reference palette of the dataviz method) ─────────────
INK        = "#191919"
INK_2      = "#666666"
GRID       = "#e6e6e6"
NFZ_RED    = "#ec4647"
GEO_GREEN  = "#008a17"
WIND_ARROW = "#6b7b8c"
FIELD_RAMP = ["#c3ccd6", "#97a6b6", "#667c94", "#34495f"]   # slate ramp light → dark: |W| bins of the 3-D field
SERIES     = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac", "#008a17", "#6a4ce2", "#ec4647"]
# sequential blue ramp (altitude) and orange ramp (power), light → dark
SEQ_BLUE   = ["#b6d5f8", "#84b9f3", "#519ced", "#257de0", "#1b64be", "#0f4a96", "#0e3d7e"]
SEQ_ORANGE = ["#fdd9c4", "#f9b38f", "#f68f5d", "#f47230", "#d75a1c", "#ae4512", "#83330c"]
# recessive sequential grey ramp for the wind-speed bands behind h(t)
SEQ_WIND   = ["#ffffff", "#eef1f4", "#dde3e9", "#c9d1da", "#b3bfcb"]


# ═══════════════════════════════════════════════════════════════════════════
#  Data
# ═══════════════════════════════════════════════════════════════════════════
class Run:
    """One optimiser run: nodes as numpy columns + metadata of trajectory.json."""

    def __init__(self, path: Path):
        path = Path(path)
        self.json_path = path / "trajectory.json" if path.is_dir() else path
        if not self.json_path.exists():
            raise FileNotFoundError(f"{self.json_path} not found (run ./build/optiballoon first)")
        self.dir = self.json_path.parent
        d = json.loads(self.json_path.read_text())
        self.summary = d["summary"]
        self.balloon = d.get("balloon", {})
        self.wind = d.get("wind_profile", {"points": [], "half_width_m": 150.0})
        self.wind_field = d.get("wind_field")      # features + horizontal slices (3-D wind), or None
        self.flat_1d = False                       # case HAS 3-D features but this run ignored them
        inp = self.dir / "input.json"
        if self.wind_field is None and inp.exists():
            try:
                self.flat_1d = bool(json.loads(inp.read_text()).get("wind_features"))
            except (ValueError, OSError):
                pass
        self.nfz = d.get("NFZ", [])
        self.geo = d.get("Geo", [])
        self.waypoints = d.get("waypoints", [])
        self.bounds = d.get("boundaries", {})
        nodes = d["trajectory"]
        col = lambda k: np.array([n[k] for n in nodes], dtype=float)
        self.t = col("t")
        self.north_km = col("x") / 1e3
        self.east_km = col("y") / 1e3
        self.alt_km = col("alt_m") / 1e3
        self.E = col("E_kj")
        self.vz = col("vz_cmd")          # NED control: + = DOWN
        self.climb = -self.vz            # climb rate commanded by the pump, + = up
        self.power = col("power_kw")
        self.wx, self.wy = col("wx"), col("wy")
        self.gs = col("ground_speed")

    @property
    def label(self) -> str:
        s = self.summary
        return f"{s['case_name']}  α={s['alpha']:.2f}" + ("  (1-D wind only)" if self.flat_1d else "")

    @property
    def title(self) -> str:
        s = self.summary
        return (f"{s['case_name']}{' (1-D wind only)' if self.flat_1d else ''} — {s['status']} in {s['iterations']} it · "
                f"t_f = {s['tf_s']/3600:.2f} h · E_f = {s['E_f_kj']/1e3:.2f} MJ · "
                f"h ∈ [{s['alt_min_m']/1e3:.1f}, {s['alt_max_m']/1e3:.1f}] km · α = {s['alpha']:.2f}")


def smooth_wind(alt_m: np.ndarray, points: list, half_width: float) -> np.ndarray:
    """Same C∞ hyperbolic smoothing as evalSmoothWindProfile (C++). Returns (n, 3) [N, E, D]."""
    alt_m = np.atleast_1d(np.asarray(alt_m, dtype=float))
    if not points:
        return np.zeros((alt_m.size, 3))
    h = np.array([p["alt"] for p in points], dtype=float)
    w = np.array([p["wind_speed"] for p in points], dtype=float)
    out = np.tile(w[0], (alt_m.size, 1))
    M = len(h)
    if M == 1:
        return out
    m = np.zeros((M - 1, 3))
    for i in range(M - 1):
        span = h[i + 1] - h[i]
        if span > 1e-6:
            m[i] = (w[i + 1] - w[i]) / span
    for k in range(M):
        m_prev = m[k - 1] if k > 0 else np.zeros(3)
        m_next = m[k] if k + 1 < M else np.zeros(3)
        dm = m_next - m_prev
        if np.all(np.abs(dm) <= 1e-15):
            continue
        spans = []
        if k > 0:
            spans.append(h[k] - h[k - 1])
        if k + 1 < M:
            spans.append(h[k + 1] - h[k])
        delta = max(1e-3, min(half_width, 0.15 * min(spans)))
        dx = alt_m - h[k]
        ramp = 0.5 * (dx + np.sqrt(dx * dx + delta * delta))
        out += ramp[:, None] * dm[None, :]
    return out


def arrow_glyph(north: float, east: float) -> str:
    """Unicode arrow for the direction the wind blows TOWARDS (8 sectors)."""
    ang = math.degrees(math.atan2(east, north)) % 360.0    # 0 = N, 90 = E
    return "↑↗→↘↓↙←↖"[int(((ang + 22.5) % 360) // 45)]


def wind_layers(run: Run, alt_lo_km: float, alt_hi_km: float):
    """Wind knots inside [alt_lo, alt_hi] with their (smoothed) vector — one arrow fan each."""
    pts = run.wind["points"]
    hw = run.wind.get("half_width_m", 150.0)
    out = []
    for p in pts:
        a = p["alt"] / 1e3
        if alt_lo_km - 1e-6 <= a <= alt_hi_km + 1e-6:
            n, e, _ = smooth_wind(np.array([p["alt"]]), pts, hw)[0]
            out.append((a, n, e))
    return out


def field_slices(run: Run, lo_km=-1e9, hi_km=1e9):
    """Horizontal slices of the 3-D wind field inside the plotted altitude band."""
    if not run.wind_field:
        return []
    return [sl for sl in run.wind_field["slices"] if lo_km - 1e-6 <= sl["alt_m"] / 1e3 <= hi_km + 1e-6]


def field_vmax(run: Run) -> float:
    return max((np.hypot(np.array(sl["W_N"]), np.array(sl["W_E"])).max() for sl in field_slices(run)), default=1.0)


def field_arrows(sl: dict, vmax: float, stride: int = 2, min_frac: float = 0.10):
    """Arrows of one slice, grouped in len(FIELD_RAMP) |W| bins.

    Returns [(xs, ys, label)] per bin, with None separators (East, North in km). The arrow is centred on the
    grid point, its length ∝ |W| (the fastest wind spans ~0.95 grid cells) and it has a V head."""
    E = np.array(sl["east_m"]) / 1e3
    N = np.array(sl["north_m"]) / 1e3
    WN, WE = np.array(sl["W_N"]), np.array(sl["W_E"])
    cell = float(E[1] - E[0]) * stride
    edges = vmax * np.array([0.25, 0.5, 0.75])
    bins = [([], []) for _ in FIELD_RAMP]
    for i in range(0, len(N), stride):
        for j in range(0, len(E), stride):
            sp = math.hypot(WN[i, j], WE[i, j])
            if sp < min_frac * vmax:
                continue
            L = 0.95 * cell * sp / vmax
            ue, un = WE[i, j] / sp, WN[i, j] / sp
            x0, y0 = E[j] - 0.5 * L * ue, N[i] - 0.5 * L * un
            x1, y1 = E[j] + 0.5 * L * ue, N[i] + 0.5 * L * un
            pts = [(x0, y0), (x1, y1)]
            for sgn in (+1, -1):
                c, s_ = math.cos(math.radians(26)), sgn * math.sin(math.radians(26))
                hx, hy = -(ue * c - un * s_), -(ue * s_ + un * c)
                pts += [None, (x1, y1), (x1 + 0.32 * L * hx, y1 + 0.32 * L * hy)]
            b = int(np.searchsorted(edges, sp))
            for p_ in pts + [None]:
                bins[b][0].append(None if p_ is None else p_[0])
                bins[b][1].append(None if p_ is None else p_[1])
    lab = [f"|W| < {edges[0]:.0f} m/s", f"{edges[0]:.0f}–{edges[1]:.0f} m/s",
           f"{edges[1]:.0f}–{edges[2]:.0f} m/s", f"> {edges[2]:.0f} m/s"]
    return [(xs, ys, lab[k]) for k, (xs, ys) in enumerate(bins)]


def vortex_rings(run: Run, n: int = 120):
    """(East, North, alt_km) of the radius-of-maximum-wind ring of every vortex feature."""
    out = []
    for f in (run.wind_field or {}).get("features", []):
        if f["type"] == "vortex":
            th = np.linspace(0, 2 * np.pi, n)
            out.append(((f["east_m"] + f["radius_m"] * np.cos(th)) / 1e3,
                        (f["north_m"] + f["radius_m"] * np.sin(th)) / 1e3, f["alt_m"] / 1e3, f))
    return out


def ring_edges(vertices_ned):
    """Edges of a prism-like volume: rings at each altitude level + verticals (for wireframes)."""
    V = np.array(vertices_ned, dtype=float)
    E_km, N_km, A_km = V[:, 1] / 1e3, V[:, 0] / 1e3, -V[:, 2] / 1e3
    rings = []
    for lvl in np.unique(np.round(A_km, 6)):
        idx = np.where(np.isclose(A_km, lvl))[0]
        cx, cy = E_km[idx].mean(), N_km[idx].mean()
        idx = idx[np.argsort(np.arctan2(N_km[idx] - cy, E_km[idx] - cx))]
        rings.append(idx)
    segs = []
    for r in rings:
        rr = list(r) + [r[0]]
        segs.append((E_km[rr], N_km[rr], A_km[rr]))
    if len(rings) == 2 and len(rings[0]) == len(rings[1]):
        for i, j in zip(rings[0], rings[1]):
            segs.append((E_km[[i, j]], N_km[[i, j]], A_km[[i, j]]))
    return E_km, N_km, A_km, segs, rings


def footprint(vertices_ned):
    """Closed horizontal footprint (East, North) in km of a volume (lowest ring)."""
    E_km, N_km, _, _, rings = ring_edges(vertices_ned)
    r = list(rings[0]) + [rings[0][0]]
    return E_km[r], N_km[r]


def plot_band(runs):
    """Altitude window (km) shown in the plots: flown band ± margin, clipped to the balloon envelope."""
    lo = min(r.alt_km.min() for r in runs)
    hi = max(r.alt_km.max() for r in runs)
    b = runs[0].balloon
    amin = b.get("alt_min_m", lo * 1e3) / 1e3
    amax = b.get("alt_max_m", hi * 1e3) / 1e3
    return max(amin, lo - 1.5), min(amax, hi + 1.5)


def wind_band_grid(run: Run, lo_km: float, hi_km: float, dz_m: float = 50.0):
    """Altitude grid (km) and smoothed wind speed / vector for the h(t) background."""
    alts = np.arange(lo_km * 1e3, hi_km * 1e3 + dz_m, dz_m)
    W = smooth_wind(alts, run.wind["points"], run.wind.get("half_width_m", 150.0))
    speed = np.hypot(W[:, 0], W[:, 1])
    return alts / 1e3, speed, W


def plateau_labels(run: Run, lo_km: float, hi_km: float):
    """One label per wind plateau (consecutive knots with the same vector)."""
    pts = [p for p in run.wind["points"] if lo_km * 1e3 <= p["alt"] <= hi_km * 1e3]
    labels, i = [], 0
    while i < len(pts):
        j = i
        while j + 1 < len(pts) and np.allclose(pts[j + 1]["wind_speed"], pts[i]["wind_speed"]):
            j += 1
        n, e, _ = pts[i]["wind_speed"]
        mid = 0.5 * (pts[i]["alt"] + pts[j]["alt"]) / 1e3
        sp = math.hypot(n, e)
        labels.append((mid, f"{arrow_glyph(n, e)} {sp:.0f} m/s" if sp >= 0.5 else "· calm"))
        i = j + 1
    return labels


# ═══════════════════════════════════════════════════════════════════════════
#  plotly back-end
# ═══════════════════════════════════════════════════════════════════════════
def _plotly_scale(colors):
    return [[i / (len(colors) - 1), c] for i, c in enumerate(colors)]


def _plotly_volumes(fig, run: Run, row=None, col=None, show_legend=True):
    import plotly.graph_objects as go
    kw = dict(row=row, col=col) if row else {}
    for kind, vols, color in (("NFZ", run.nfz, NFZ_RED), ("Geo", run.geo, GEO_GREEN)):
        for k, v in enumerate(vols):
            E_km, N_km, A_km, segs, _ = ring_edges(v["vertices_ned"])
            hard = v.get("strictness", 1.0) >= 1.0
            name = f"{kind} {v.get('id', k + 1)} ({'hard' if hard else 'soft'})"
            fig.add_trace(go.Mesh3d(x=E_km, y=N_km, z=A_km, alphahull=0, color=color,
                                    opacity=0.28 if hard else 0.14, name=name, showlegend=False,
                                    hoverinfo="name", flatshading=True), **kw)
            for s_i, (xs, ys, zs) in enumerate(segs):
                fig.add_trace(go.Scatter3d(x=xs, y=ys, z=zs, mode="lines",
                                           line=dict(color=color, width=3), name=name,
                                           legendgroup=name, hoverinfo="skip",
                                           showlegend=show_legend and s_i == 0), **kw)


def _plotly_wind_arrows(fig, run: Run, lo_km, hi_km, xr, yr, row=None, col=None):
    """A 3×3 fan of horizontal arrows per wind knot (shaft + V head, one recessive colour).

    Drawn as plain 3-D polylines (not go.Cone): their length is in data units, so they
    stay readable whatever the aspect ratio of the scene."""
    import plotly.graph_objects as go
    kw = dict(row=row, col=col) if row else {}
    L = 0.07 * max(xr[1] - xr[0], yr[1] - yr[0])          # arrow length [km]
    gx = np.linspace(xr[0] + L, xr[1] - L, 3)
    gy = np.linspace(yr[0] + L, yr[1] - L, 3)
    X, Y, Z, txt = [], [], [], []
    for a, n, e in wind_layers(run, lo_km, hi_km):
        sp = math.hypot(n, e)
        if sp < 0.5:
            continue
        ue, un = e / sp, n / sp                            # unit vector (East, North)
        label = f"wind {a:.1f} km: N {n:+.1f} · E {e:+.1f} m/s ({sp:.1f} m/s)"
        for x in gx:
            for y in gy:
                x0, y0 = x - 0.5 * L * ue, y - 0.5 * L * un
                x1, y1 = x + 0.5 * L * ue, y + 0.5 * L * un
                pts = [(x0, y0), (x1, y1)]
                for sgn in (+1, -1):                       # V head at ±28°
                    c, s_ = math.cos(math.radians(28)), sgn * math.sin(math.radians(28))
                    hx, hy = -(ue * c - un * s_), -(ue * s_ + un * c)
                    pts += [None, (x1, y1), (x1 + 0.3 * L * hx, y1 + 0.3 * L * hy)]
                for p_ in pts + [None]:
                    X.append(None if p_ is None else p_[0]); Y.append(None if p_ is None else p_[1])
                    Z.append(None if p_ is None else a); txt.append(label)
    if X:
        fig.add_trace(go.Scatter3d(x=X, y=Y, z=Z, mode="lines", line=dict(color=WIND_ARROW, width=3),
                                   opacity=0.6, name="wind (knots of the profile)", text=txt, hoverinfo="text"), **kw)


def _plotly_field(fig, run: Run, lo_km, hi_km, row=None, col=None):
    """3-D wind field: one horizontal slice of arrows per feature altitude (length and shade ∝ |W|) and the
    radius ring of every vortex."""
    import plotly.graph_objects as go
    kw = dict(row=row, col=col) if row else {}
    vmax = field_vmax(run)
    first = True
    for sl in field_slices(run, lo_km, hi_km):
        a = sl["alt_m"] / 1e3
        for k, (xs, ys, lab) in enumerate(field_arrows(sl, vmax)):
            if not xs:
                continue
            fig.add_trace(go.Scatter3d(
                x=xs, y=ys, z=[None if x is None else a for x in xs], mode="lines",
                line=dict(color=FIELD_RAMP[k], width=3), name=f"3-D wind · {lab}", legendgroup="field",
                showlegend=first and k == len(FIELD_RAMP) - 1, hoverinfo="skip"), **kw)
        first = False
    for rx, ry, a, f in vortex_rings(run):
        if lo_km <= a <= hi_km:
            fig.add_trace(go.Scatter3d(x=rx, y=ry, z=np.full_like(rx, a), mode="lines",
                                       line=dict(color=INK_2, width=2, dash="dash"),
                                       name=f"gyre: radius of max wind R = {f['radius_m'] / 1e3:.0f} km "
                                            f"(V = {f['peak_speed_mps']:.0f} m/s)",
                                       hoverinfo="name"), **kw)


def _plotly_wind(fig, run: Run, lo_km, hi_km, xr, yr, row=None, col=None):
    """Wind backdrop of the 3-D scene: the 3-D field when the case has one, else the knot fans."""
    if run.wind_field:
        _plotly_field(fig, run, lo_km, hi_km, row, col)
    else:
        _plotly_wind_arrows(fig, run, lo_km, hi_km, xr, yr, row, col)


def _plotly_field_plan(fig, run: Run, lo_km, hi_km, row, col):
    """Plan-view backdrop: the slice at the first feature altitude (the one the balloon rides) + vortex rings."""
    import plotly.graph_objects as go
    sls = field_slices(run, lo_km, hi_km)
    if not sls:
        return None
    sl = sls[0]
    vmax = field_vmax(run)
    for k, (xs, ys, lab) in enumerate(field_arrows(sl, vmax, stride=1)):
        if xs:
            fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color=FIELD_RAMP[k], width=1.5),
                                     name=f"wind {sl['alt_m'] / 1e3:.1f} km · {lab}", showlegend=False,
                                     hoverinfo="skip"), row=row, col=col)
    for rx, ry, a, f in vortex_rings(run):
        fig.add_trace(go.Scatter(x=rx, y=ry, mode="lines", line=dict(color=INK_2, width=1.5, dash="dash"),
                                 showlegend=False, hoverinfo="skip"), row=row, col=col)
    return sl["alt_m"] / 1e3


def _scene_layout(runs, lo_km, hi_km):
    xs = np.concatenate([r.east_km for r in runs])
    ys = np.concatenate([r.north_km for r in runs])
    for r in runs:
        for v in r.nfz + r.geo:
            V = np.array(v["vertices_ned"], dtype=float)
            xs = np.concatenate([xs, V[:, 1] / 1e3]); ys = np.concatenate([ys, V[:, 0] / 1e3])
    for r in runs:
        for sl in field_slices(r):
            xs = np.concatenate([xs, [sl["east_m"][0] / 1e3, sl["east_m"][-1] / 1e3]])
            ys = np.concatenate([ys, [sl["north_m"][0] / 1e3, sl["north_m"][-1] / 1e3]])
    pad = 0.06 * max(np.ptp(xs), np.ptp(ys), 1.0)
    xr = (xs.min() - pad, xs.max() + pad)
    yr = (ys.min() - pad, ys.max() + pad)
    big = max(xr[1] - xr[0], yr[1] - yr[0])
    scene = dict(
        xaxis=dict(title="East [km]", range=xr, gridcolor=GRID, backgroundcolor="white"),
        yaxis=dict(title="North [km]", range=yr, gridcolor=GRID, backgroundcolor="white"),
        zaxis=dict(title="altitude [km]", range=(lo_km, hi_km), gridcolor=GRID, backgroundcolor="white"),
        aspectmode="manual",
        aspectratio=dict(x=(xr[1] - xr[0]) / big, y=(yr[1] - yr[0]) / big, z=0.5),
        camera=dict(eye=dict(x=-0.95, y=-1.15, z=0.62)),
    )
    return scene, xr, yr


def plotly_single(run: Run, color_by: str, out: Path):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    lo, hi = plot_band([run])
    fig = make_subplots(
        rows=3, cols=2, row_heights=[0.52, 0.24, 0.24], vertical_spacing=0.07, horizontal_spacing=0.08,
        specs=[[{"type": "scene", "colspan": 2}, None], [{}, {}], [{}, {}]],
        subplot_titles=("", "altitude h(t) over the wind layers", "climb rate ḣ_cmd(t) = −v_z",
                        "energy used E(t)", "plan view (colour = altitude)"))

    # ── 3-D trajectory ───────────────────────────────────────────────────
    if color_by == "power":
        cval, cscale, ctitle = run.power, _plotly_scale(SEQ_ORANGE), "P [kW]"
    else:
        cval, cscale, ctitle = run.alt_km, _plotly_scale(SEQ_BLUE), "h [km]"
    hover = [f"t = {t/60:.1f} min<br>h = {h:.3f} km<br>ḣ_cmd = {-v:+.2f} m/s<br>E = {e:.0f} kJ"
             f"<br>P = {p:.2f} kW<br>|V_g| = {g:.1f} m/s"
             for t, h, v, e, p, g in zip(run.t, run.alt_km, run.vz, run.E, run.power, run.gs)]
    fig.add_trace(go.Scatter3d(
        x=run.east_km, y=run.north_km, z=run.alt_km, mode="lines+markers", name="trajectory",
        line=dict(color=cval, colorscale=cscale, width=7),
        marker=dict(size=2.5, color=cval, colorscale=cscale,
                    colorbar=dict(title=ctitle, len=0.42, y=0.79, x=1.0, thickness=14)),
        text=hover, hoverinfo="text"), row=1, col=1)
    # ground track (shadow) at the bottom of the box
    fig.add_trace(go.Scatter3d(x=run.east_km, y=run.north_km, z=np.full_like(run.alt_km, lo),
                               mode="lines", line=dict(color="#b3b3b3", width=3),
                               name="ground track", hoverinfo="skip"), row=1, col=1)
    fig.add_trace(go.Scatter3d(x=[run.east_km[0]], y=[run.north_km[0]], z=[run.alt_km[0]],
                               mode="markers+text", text=["A"], textposition="top center",
                               marker=dict(size=6, color=INK, symbol="circle"),
                               name="start A", hoverinfo="name"), row=1, col=1)
    fig.add_trace(go.Scatter3d(x=[run.east_km[-1]], y=[run.north_km[-1]], z=[run.alt_km[-1]],
                               mode="markers+text", text=["B"], textposition="top center",
                               marker=dict(size=6, color=INK, symbol="diamond"),
                               name="goal B", hoverinfo="name"), row=1, col=1)
    _plotly_volumes(fig, run, 1, 1)
    scene, xr, yr = _scene_layout([run], lo, hi)
    _plotly_wind(fig, run, lo, hi, xr, yr, 1, 1)

    # ── h(t) over the wind bands ─────────────────────────────────────────
    t_h = run.t / 3600.0
    alts, speed, W = wind_band_grid(run, lo, hi)
    hov = [[f"h = {a:.2f} km · viento N {n:+.1f}, E {e:+.1f} m/s ({s:.1f} m/s)"]
           for a, n, e, s in zip(alts, W[:, 0], W[:, 1], speed)]
    # x has 2 entries for 1 column → plotly reads them as cell EDGES: the band spans [0, t_f]
    fig.add_trace(go.Heatmap(x=[t_h[0], t_h[-1]], y=alts, z=speed[:, None],
                             colorscale=_plotly_scale(SEQ_WIND), showscale=False, text=hov,
                             hoverinfo="text", name="|W|"), row=2, col=1)
    fig.add_trace(go.Scatter(x=t_h, y=run.alt_km, mode="lines", line=dict(color=SERIES[0], width=2),
                             name="h(t)", showlegend=False,
                             hovertemplate="t = %{x:.2f} h<br>h = %{y:.3f} km<extra></extra>"), row=2, col=1)
    for a, lab in plateau_labels(run, lo, hi):
        fig.add_annotation(x=t_h[-1], y=a, text=lab, showarrow=False, xanchor="right",
                           font=dict(size=10, color=INK_2), row=2, col=1)

    # ── v_z(t) ───────────────────────────────────────────────────────────
    vmax = run.balloon.get("vz_max_mps")
    fig.add_trace(go.Scatter(x=t_h, y=run.climb, mode="lines", line=dict(color=SERIES[0], width=2),
                             name="ḣ_cmd", showlegend=False,
                             hovertemplate="t = %{x:.2f} h<br>ḣ_cmd = %{y:+.3f} m/s<extra></extra>"), row=2, col=2)
    if vmax:
        for s in (-1, 1):
            fig.add_hline(y=s * vmax, line=dict(color=INK_2, width=1, dash="dot"), row=2, col=2)

    # ── E(t) ─────────────────────────────────────────────────────────────
    fig.add_trace(go.Scatter(x=t_h, y=run.E / 1e3, mode="lines", line=dict(color=SERIES[0], width=2),
                             name="E", showlegend=False,
                             hovertemplate="t = %{x:.2f} h<br>E = %{y:.3f} MJ<extra></extra>"), row=3, col=1)

    # ── plan view ────────────────────────────────────────────────────────
    a_field = _plotly_field_plan(fig, run, lo, hi, 3, 2)
    if a_field is not None:
        _retitle(fig, "plan view", f"plan view (colour = altitude) · arrows: wind at {a_field:.1f} km")
    for kind, vols, color in (("NFZ", run.nfz, NFZ_RED), ("Geo", run.geo, GEO_GREEN)):
        for v in vols:
            fx, fy = footprint(v["vertices_ned"])
            fig.add_trace(go.Scatter(x=fx, y=fy, fill="toself", mode="lines",
                                     line=dict(color=color, width=1.5), fillcolor=color, opacity=0.3,
                                     name=f"{kind} {v.get('id', '')}", showlegend=False,
                                     hoverinfo="name"), row=3, col=2)
    fig.add_trace(go.Scatter(x=run.east_km, y=run.north_km, mode="lines+markers",
                             line=dict(color="#b3b3b3", width=1),
                             marker=dict(size=5, color=run.alt_km, colorscale=_plotly_scale(SEQ_BLUE)),
                             name="plan", showlegend=False, text=hover, hoverinfo="text"), row=3, col=2)
    fig.add_trace(go.Scatter(x=[run.east_km[0], run.east_km[-1]], y=[run.north_km[0], run.north_km[-1]],
                             mode="markers+text", text=["A", "B"], textposition="top center",
                             marker=dict(size=9, color=INK), showlegend=False, hoverinfo="skip"),
                  row=3, col=2)

    _style_2d(fig)
    fig.update_xaxes(title_text="t [h]", row=2, col=1); fig.update_yaxes(title_text="h [km]", range=(lo, hi), row=2, col=1)
    fig.update_xaxes(title_text="t [h]", row=2, col=2); fig.update_yaxes(title_text="ḣ_cmd [m/s]  (+ up)", row=2, col=2)
    fig.update_xaxes(title_text="t [h]", row=3, col=1); fig.update_yaxes(title_text="E [MJ]", row=3, col=1)
    fig.update_xaxes(title_text="East [km]", row=3, col=2)
    fig.update_yaxes(title_text="North [km]", scaleanchor="x4", scaleratio=1, row=3, col=2)
    fig.update_layout(scene=scene, title=dict(text=run.title, font=dict(size=15, color=INK)),
                      height=1300, width=1250, template="plotly_white",
                      legend=dict(x=0.0, y=1.0, bgcolor="rgba(255,255,255,0.7)"),
                      margin=dict(l=60, r=40, t=70, b=50))
    fig.write_html(out, include_plotlyjs=True)
    return out


def _retitle(fig, startswith: str, text: str):
    """Rewrite the subplot title that starts with `startswith` (annotations also hold the plateau labels)."""
    for a in fig.layout.annotations:
        if a.text and a.text.startswith(startswith):
            a.text = text
            return


def _style_2d(fig):
    fig.update_xaxes(gridcolor=GRID, zeroline=False, linecolor="#cccccc", tickfont=dict(color=INK_2))
    fig.update_yaxes(gridcolor=GRID, zeroline=False, linecolor="#cccccc", tickfont=dict(color=INK_2))
    for a in fig.layout.annotations:
        if a.font is None or a.font.size is None:
            a.font = dict(size=12, color=INK)


def plotly_compare(runs, out: Path):
    import plotly.graph_objects as go
    from plotly.subplots import make_subplots

    lo, hi = plot_band(runs)
    fig = make_subplots(
        rows=3, cols=2, row_heights=[0.5, 0.25, 0.25], vertical_spacing=0.07, horizontal_spacing=0.08,
        specs=[[{"type": "scene", "colspan": 2}, None], [{}, {}], [{}, {}]],
        subplot_titles=("", "altitude h(t)", "Pareto front t_f ↔ E_f",
                        "energy used E(t)", "plan view"))
    for i, r in enumerate(runs):
        c = SERIES[i] if i < len(SERIES) else INK_2
        g = f"run{i}"
        name = r.label
        fig.add_trace(go.Scatter3d(x=r.east_km, y=r.north_km, z=r.alt_km, mode="lines", name=name,
                                   legendgroup=g, line=dict(color=c, width=6),
                                   hovertemplate=f"{name}<br>h = %{{z:.2f}} km<extra></extra>"), row=1, col=1)
        t_h = r.t / 3600.0
        fig.add_trace(go.Scatter(x=t_h, y=r.alt_km, mode="lines", line=dict(color=c, width=2),
                                 legendgroup=g, showlegend=False, name=name,
                                 hovertemplate=f"{name}<br>t = %{{x:.2f}} h · h = %{{y:.2f}} km<extra></extra>"),
                      row=2, col=1)
        fig.add_trace(go.Scatter(x=t_h, y=r.E / 1e3, mode="lines", line=dict(color=c, width=2),
                                 legendgroup=g, showlegend=False, name=name,
                                 hovertemplate=f"{name}<br>t = %{{x:.2f}} h · E = %{{y:.2f}} MJ<extra></extra>"),
                      row=3, col=1)
        fig.add_trace(go.Scatter(x=r.east_km, y=r.north_km, mode="lines", line=dict(color=c, width=2),
                                 legendgroup=g, showlegend=False, name=name, hoverinfo="name"), row=3, col=2)
    # Pareto front: line through the runs sorted by α, labelled points
    order = sorted(range(len(runs)), key=lambda k: runs[k].summary["alpha"])
    tf = [runs[k].summary["tf_s"] / 3600 for k in order]
    ef = [runs[k].summary["E_f_kj"] / 1e3 for k in order]
    fig.add_trace(go.Scatter(x=tf, y=ef, mode="lines", line=dict(color="#b3b3b3", width=1.5, dash="dot"),
                             showlegend=False, hoverinfo="skip"), row=2, col=2)
    for k in order:
        r = runs[k]
        fig.add_trace(go.Scatter(x=[r.summary["tf_s"] / 3600], y=[r.summary["E_f_kj"] / 1e3],
                                 mode="markers+text", text=[f"α={r.summary['alpha']:.2f}"],
                                 textposition="top right", textfont=dict(color=INK_2),
                                 marker=dict(size=11, color=SERIES[k] if k < len(SERIES) else INK_2,
                                             line=dict(color="white", width=2)),
                                 legendgroup=f"run{k}", showlegend=False,
                                 hovertemplate=f"{r.label}<br>t_f = %{{x:.2f}} h<br>E_f = %{{y:.2f}} MJ"
                                               f"<br>{r.summary['iterations']} it<extra></extra>"),
                      row=2, col=2)
    pad = 0.12 * max(max(tf) - min(tf), 0.1)
    fig.update_xaxes(range=(min(tf) - pad, max(tf) + 1.6 * pad), row=2, col=2)
    _plotly_volumes(fig, runs[0], 1, 1)
    for v in runs[0].nfz:
        fx, fy = footprint(v["vertices_ned"])
        fig.add_trace(go.Scatter(x=fx, y=fy, fill="toself", mode="lines", line=dict(color=NFZ_RED),
                                 fillcolor=NFZ_RED, opacity=0.3, showlegend=False, hoverinfo="skip"),
                      row=3, col=2)
    scene, xr, yr = _scene_layout(runs, lo, hi)
    frun = next((r for r in runs if r.wind_field), runs[0])     # the run that carries the 3-D field (if any)
    _plotly_wind(fig, frun, lo, hi, xr, yr, 1, 1)
    a_field = _plotly_field_plan(fig, frun, lo, hi, 3, 2) if frun.wind_field else None
    if a_field is not None:
        _retitle(fig, "plan view", f"plan view · arrows: wind at {a_field:.1f} km")
    _style_2d(fig)
    fig.update_xaxes(title_text="t [h]", row=2, col=1); fig.update_yaxes(title_text="h [km]", row=2, col=1)
    fig.update_xaxes(title_text="t_f [h]", row=2, col=2); fig.update_yaxes(title_text="E_f [MJ]", row=2, col=2)
    fig.update_xaxes(title_text="t [h]", row=3, col=1); fig.update_yaxes(title_text="E [MJ]", row=3, col=1)
    fig.update_xaxes(title_text="East [km]", row=3, col=2)
    fig.update_yaxes(title_text="North [km]", scaleanchor="x4", scaleratio=1, row=3, col=2)
    fig.update_layout(scene=scene, height=1300, width=1250, template="plotly_white",
                      title=dict(text="Comparison of runs — " + ", ".join(r.label for r in runs),
                                 font=dict(size=15, color=INK)),
                      legend=dict(x=0.0, y=1.0, bgcolor="rgba(255,255,255,0.7)"),
                      margin=dict(l=60, r=40, t=70, b=50))
    fig.write_html(out, include_plotlyjs=True)
    return out


# ═══════════════════════════════════════════════════════════════════════════
#  matplotlib back-end (fallback)
# ═══════════════════════════════════════════════════════════════════════════
def _mpl():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap
    plt.rcParams.update({"axes.edgecolor": "#cccccc", "axes.grid": True, "grid.color": GRID,
                         "axes.labelcolor": INK, "xtick.color": INK_2, "ytick.color": INK_2,
                         "font.size": 9})
    return plt, LinearSegmentedColormap


def _mpl_volumes(ax3, run: Run):
    for vols, color in ((run.nfz, NFZ_RED), (run.geo, GEO_GREEN)):
        for v in vols:
            *_, segs, _ = ring_edges(v["vertices_ned"])
            for xs, ys, zs in segs:
                ax3.plot(xs, ys, zs, color=color, lw=1.5)


def _mpl_field(ax3, ax2, run: Run, lo, hi):
    """3-D wind field: slices of arrows on the 3-D axes (ax3, may be None) and the first slice on the plan
    view (ax2, may be None), plus the vortex rings."""
    vmax = field_vmax(run)
    for n_sl, sl in enumerate(field_slices(run, lo, hi)):
        a = sl["alt_m"] / 1e3
        for k, (xs, ys, _) in enumerate(field_arrows(sl, vmax, stride=1 if (ax3 is None and n_sl == 0) else 2)):
            start = 0
            for end in [i for i, x in enumerate(xs) if x is None]:      # None-separated polylines → segments
                if end - start >= 2:
                    if ax3 is not None:
                        ax3.plot(xs[start:end], ys[start:end], [a] * (end - start), color=FIELD_RAMP[k], lw=1.1)
                    elif n_sl == 0:
                        ax2.plot(xs[start:end], ys[start:end], color=FIELD_RAMP[k], lw=0.9, zorder=1)
                start = end + 1
    for rx, ry, a, f in vortex_rings(run):
        if ax3 is not None:
            ax3.plot(rx, ry, np.full_like(rx, a), color=INK_2, ls="--", lw=1.2)
        if ax2 is not None:
            ax2.plot(rx, ry, color=INK_2, ls="--", lw=1.0, zorder=1)


def _mpl_wind(ax3, run: Run, lo, hi, xr, yr):
    if run.wind_field:
        _mpl_field(ax3, None, run, lo, hi)
        return
    span = max(xr[1] - xr[0], yr[1] - yr[0])
    for a, n, e in wind_layers(run, lo, hi):
        sp = math.hypot(n, e)
        if sp < 0.5:
            continue
        for x in np.linspace(*xr, 3):
            for y in np.linspace(*yr, 3):
                ax3.quiver(x, y, a, e / sp, n / sp, 0, length=0.07 * span, color=WIND_ARROW,
                           alpha=0.6, arrow_length_ratio=0.35, lw=1)


def _mpl_ranges(runs):
    xs = np.concatenate([r.east_km for r in runs]); ys = np.concatenate([r.north_km for r in runs])
    for v in runs[0].nfz + runs[0].geo:
        V = np.array(v["vertices_ned"]); xs = np.r_[xs, V[:, 1] / 1e3]; ys = np.r_[ys, V[:, 0] / 1e3]
    for r in runs:
        for sl in field_slices(r):
            xs = np.r_[xs, sl["east_m"][0] / 1e3, sl["east_m"][-1] / 1e3]
            ys = np.r_[ys, sl["north_m"][0] / 1e3, sl["north_m"][-1] / 1e3]
    pad = 0.06 * max(np.ptp(xs), np.ptp(ys), 1.0)
    return (xs.min() - pad, xs.max() + pad), (ys.min() - pad, ys.max() + pad)


def _mpl_box(ax3, xr, yr):
    """Aspect ratio true in plan, neither side under 55 % of the other, zoomed to fill the panel."""
    dx, dy = xr[1] - xr[0], yr[1] - yr[0]
    big = max(dx, dy)
    ax3.set_box_aspect((max(dx, 0.55 * big), max(dy, 0.55 * big), 0.42 * big), zoom=1.25)
    ax3.xaxis.labelpad = ax3.yaxis.labelpad = 10
    ax3.set_facecolor("white")


def mpl_single(run: Run, color_by: str, out: Path):
    plt, LSC = _mpl()
    lo, hi = plot_band([run])
    cmap = LSC.from_list("seq", SEQ_ORANGE if color_by == "power" else SEQ_BLUE)
    cval = run.power if color_by == "power" else run.alt_km
    fig = plt.figure(figsize=(13, 14))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.9, 1, 1], hspace=0.35, wspace=0.22)
    ax3 = fig.add_subplot(gs[0, :], projection="3d")
    xr, yr = _mpl_ranges([run])
    for i in range(len(run.t) - 1):
        ax3.plot(run.east_km[i:i + 2], run.north_km[i:i + 2], run.alt_km[i:i + 2],
                 color=cmap((cval[i] - cval.min()) / max(np.ptp(cval), 1e-9)), lw=2.5)
    ax3.plot(run.east_km, run.north_km, np.full_like(run.alt_km, lo), color="#b3b3b3", lw=1)
    ax3.scatter(*[[v[0], v[-1]] for v in (run.east_km, run.north_km, run.alt_km)], color=INK, s=25)
    _mpl_volumes(ax3, run)
    _mpl_wind(ax3, run, lo, hi, xr, yr)
    ax3.set(xlim=xr, ylim=yr, zlim=(lo, hi), xlabel="East [km]", ylabel="North [km]")
    _mpl_box(ax3, xr, yr)
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(cval.min(), cval.max()))
    fig.colorbar(sm, ax=ax3, shrink=0.55, pad=0.12, label="P [kW]" if color_by == "power" else "altitude h [km]")
    fig.suptitle(run.title, color=INK, fontsize=12, y=0.93)

    t_h = run.t / 3600
    ax = fig.add_subplot(gs[1, 0])
    alts, speed, _ = wind_band_grid(run, lo, hi)
    ax.pcolormesh([t_h[0], t_h[-1]], alts, np.column_stack([speed, speed])[:-1, :-1],
                  cmap=LSC.from_list("w", SEQ_WIND), shading="flat")
    ax.plot(t_h, run.alt_km, color=SERIES[0], lw=2)
    for a, lab in plateau_labels(run, lo, hi):
        ax.text(t_h[-1], a, lab + " ", ha="right", va="center", color=INK_2, fontsize=8)
    ax.set(xlabel="t [h]", ylabel="h [km]", ylim=(lo, hi), title="altitude h(t) over the wind layers")

    ax = fig.add_subplot(gs[1, 1])
    ax.plot(t_h, run.climb, color=SERIES[0], lw=2)
    vmax = run.balloon.get("vz_max_mps")
    if vmax:
        ax.axhline(vmax, color=INK_2, ls=":", lw=1); ax.axhline(-vmax, color=INK_2, ls=":", lw=1)
    ax.set(xlabel="t [h]", ylabel="ḣ_cmd [m/s]  (+ up)", title="climb rate ḣ_cmd(t) = −v_z")

    ax = fig.add_subplot(gs[2, 0])
    ax.plot(t_h, run.E / 1e3, color=SERIES[0], lw=2)
    ax.set(xlabel="t [h]", ylabel="E [MJ]", title="energy used E(t)")

    ax = fig.add_subplot(gs[2, 1])
    if run.wind_field:
        _mpl_field(None, ax, run, lo, hi)
    for vols, color in ((run.nfz, NFZ_RED), (run.geo, GEO_GREEN)):
        for v in vols:
            fx, fy = footprint(v["vertices_ned"]); ax.fill(fx, fy, color=color, alpha=0.3)
    ax.plot(run.east_km, run.north_km, color="#b3b3b3", lw=1)
    ax.scatter(run.east_km, run.north_km, c=run.alt_km, cmap=LSC.from_list("b", SEQ_BLUE), s=12, zorder=3)
    for lbl, i in (("A", 0), ("B", -1)):
        ax.annotate(lbl, (run.east_km[i], run.north_km[i]), xytext=(4, 4), textcoords="offset points")
    ax.set(xlabel="East [km]", ylabel="North [km]", title="plan view (colour = altitude)")
    ax.set_aspect("equal", adjustable="datalim")
    fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.close(fig)
    return out


def mpl_compare(runs, out: Path):
    plt, _ = _mpl()
    lo, hi = plot_band(runs)
    fig = plt.figure(figsize=(13, 14))
    gs = fig.add_gridspec(3, 2, height_ratios=[1.9, 1, 1], hspace=0.35, wspace=0.22)
    ax3 = fig.add_subplot(gs[0, :], projection="3d")
    xr, yr = _mpl_ranges(runs)
    axh, axp = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    axe, axm = fig.add_subplot(gs[2, 0]), fig.add_subplot(gs[2, 1])
    for i, r in enumerate(runs):
        c = SERIES[i] if i < len(SERIES) else INK_2
        ax3.plot(r.east_km, r.north_km, r.alt_km, color=c, lw=2.5, label=r.label)
        axh.plot(r.t / 3600, r.alt_km, color=c, lw=2)
        axe.plot(r.t / 3600, r.E / 1e3, color=c, lw=2)
        axm.plot(r.east_km, r.north_km, color=c, lw=2)
        axp.scatter(r.summary["tf_s"] / 3600, r.summary["E_f_kj"] / 1e3, color=c, s=60,
                    edgecolor="white", zorder=3)
        axp.annotate(f"α={r.summary['alpha']:.2f}", (r.summary["tf_s"] / 3600, r.summary["E_f_kj"] / 1e3),
                     xytext=(5, 5), textcoords="offset points", color=INK_2)
    order = sorted(runs, key=lambda r: r.summary["alpha"])
    axp.plot([r.summary["tf_s"] / 3600 for r in order], [r.summary["E_f_kj"] / 1e3 for r in order],
             color="#b3b3b3", ls=":", zorder=1)
    frun = next((r for r in runs if r.wind_field), runs[0])
    _mpl_volumes(ax3, runs[0]); _mpl_wind(ax3, frun, lo, hi, xr, yr)
    if frun.wind_field:
        _mpl_field(None, axm, frun, lo, hi)
    for v in runs[0].nfz:
        fx, fy = footprint(v["vertices_ned"]); axm.fill(fx, fy, color=NFZ_RED, alpha=0.3)
    ax3.set(xlim=xr, ylim=yr, zlim=(lo, hi), xlabel="East [km]", ylabel="North [km]")
    _mpl_box(ax3, xr, yr)
    ax3.legend(loc="upper left"); ax3.set_title("Comparison of runs", color=INK)
    axh.set(xlabel="t [h]", ylabel="h [km]", title="altitude h(t)")
    axp.set(xlabel="t_f [h]", ylabel="E_f [MJ]", title="Pareto front t_f ↔ E_f")
    axe.set(xlabel="t [h]", ylabel="E [MJ]", title="energy used E(t)")
    axm.set(xlabel="East [km]", ylabel="North [km]", title="plan view"); axm.set_aspect("equal", adjustable="datalim")
    fig.savefig(out, dpi=130, bbox_inches="tight")
    plt.close(fig)
    return out


# ═══════════════════════════════════════════════════════════════════════════
#  CLI
# ═══════════════════════════════════════════════════════════════════════════
def have_plotly() -> bool:
    try:
        import plotly  # noqa: F401
        return True
    except ImportError:
        return False


def open_in_browser(path: Path) -> None:
    """Open a result file. Under WSL there is usually no Linux browser: use the Windows one."""
    import shutil
    import subprocess
    import webbrowser
    in_wsl = "microsoft" in Path("/proc/version").read_text().lower() if Path("/proc/version").exists() else False
    if in_wsl and shutil.which("wslpath"):
        win = subprocess.run(["wslpath", "-w", str(path)], capture_output=True, text=True).stdout.strip()
        # explorer.exe returns exit code 1 even on success, so the code is ignored
        for opener in (["wslview", str(path)], ["explorer.exe", win], ["cmd.exe", "/c", "start", "", win]):
            if shutil.which(opener[0]):
                subprocess.run(opener, check=False)
                return
    if not webbrowser.open(path.as_uri()):
        print(f"[viz] no browser found; open this file manually: {path}", file=sys.stderr)


def have_matplotlib() -> bool:
    try:
        import matplotlib  # noqa: F401
        return True
    except ImportError:
        return False


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("result", nargs="?", help="results folder (or trajectory.json)")
    ap.add_argument("--compare", nargs="+", metavar="DIR", help="overlay several runs (Pareto front)")
    ap.add_argument("--color", choices=("altitude", "power"), default="altitude",
                    help="colour of the 3-D trajectory (default: altitude)")
    ap.add_argument("--backend", choices=("auto", "plotly", "matplotlib"), default="auto")
    ap.add_argument("--out", help="output file (default: <dir>/trajectory_3d.html|png; with "
                                  "--compare, <parent of the first DIR>/compare_3d.html|png)")
    ap.add_argument("--show", action="store_true", help="open the result in the browser")
    a = ap.parse_args(argv)
    if not a.result and not a.compare:
        ap.error("give a results folder or --compare DIR [DIR ...]")

    backend = a.backend
    if backend == "auto":
        backend = "plotly" if have_plotly() else "matplotlib"
        if backend == "matplotlib":
            print("[viz] plotly not available → matplotlib (static PNG)", file=sys.stderr)
    elif backend == "plotly" and not have_plotly():
        print("[viz] plotly not installed: pip install -r viz/requirements.txt", file=sys.stderr)
        return 1
    if backend == "matplotlib" and not have_matplotlib():
        print("[viz] neither plotly nor matplotlib is installed:\n"
              "      python3 -m venv .venv && .venv/bin/pip install -r viz/requirements.txt\n"
              "      .venv/bin/python viz/plot_balloon_3d.py ...", file=sys.stderr)
        return 1
    ext = ".html" if backend == "plotly" else ".png"

    if a.compare:
        runs = [Run(Path(d)) for d in a.compare]
        out = Path(a.out) if a.out else Path(a.compare[0]).resolve().parent / f"compare_3d{ext}"
        out = (plotly_compare if backend == "plotly" else mpl_compare)(runs, out)
    else:
        run = Run(Path(a.result))
        out = Path(a.out) if a.out else run.dir / f"trajectory_3d{ext}"
        out = (plotly_single if backend == "plotly" else mpl_single)(run, a.color, out)
    print(f"[viz] {out}")
    if a.show:
        open_in_browser(Path(out).resolve())
    return 0


if __name__ == "__main__":
    sys.exit(main())
