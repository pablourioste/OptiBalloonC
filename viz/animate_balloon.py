#!/usr/bin/env python3
"""
OptiBalloonC — animated GIF of a run with a 3-D wind field.

    python3 viz/animate_balloon.py results/case06 --out docs/img/cover.gif

Left: the balloon riding the gyre in 3-D. Right: altitude and energy as they are spent.
"""
import argparse
from pathlib import Path

import numpy as np
from PIL import Image

import plot_balloon_3d as pb

BG, INK, MUTED, GRID = "#0f1720", "#e8eef4", "#8a9aab", "#263442"
PATH, ENERGY = "#338ced", "#e76624"


def main():
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[1])
    ap.add_argument("result")
    ap.add_argument("--out", default="cover.gif")
    ap.add_argument("--frames", type=int, default=60)
    a = ap.parse_args()
    plt, _ = pb._mpl()
    plt.rcParams.update({"axes.grid": False, "text.color": INK})
    run = pb.Run(Path(a.result))

    # Uniform time steps, so the balloon moves at its real relative speed.
    t = np.linspace(0, run.t[-1], a.frames)
    x, y, h, e = (np.interp(t, run.t, v) for v in (run.east_km, run.north_km, run.alt_km, run.E / 1e3))
    lo, hi = pb.plot_band([run])
    xr, yr = pb._mpl_ranges([run])

    fig = plt.figure(figsize=(12, 5), dpi=80, facecolor=BG)
    ax = fig.add_axes([-0.04, -0.12, 0.70, 1.24], projection="3d", facecolor=BG)
    ax.set(xlim=xr, ylim=yr, zlim=(lo, hi))
    ax.set_box_aspect((xr[1] - xr[0], yr[1] - yr[0], 0.40 * (xr[1] - xr[0])), zoom=1.12)
    ax.view_init(elev=32, azim=-62)
    ax.set_axis_off()
    vmax = pb.field_vmax(run)
    for sl in pb.field_slices(run, lo, hi):
        for k, (xs, ys, _) in enumerate(pb.field_arrows(sl, vmax, stride=1)):
            start = 0
            for end in (i for i, v in enumerate(xs) if v is None):
                if end - start >= 2:
                    ax.plot(xs[start:end], ys[start:end], [sl["alt_m"] / 1e3] * (end - start),
                            color="#5f7f9f", lw=0.9, alpha=0.25 + 0.2 * k)
                start = end + 1
    for px, py, lbl in ((x[0], y[0], "A"), (x[-1], y[-1], "B")):
        ax.plot([px], [py], [h[0]], "o", color=INK, ms=6)
        ax.text(px, py - 9, h[0], lbl, color=INK, fontsize=14, weight="bold")
    ax.plot(x, y, np.full_like(h, lo), color=GRID, lw=1.5)
    trail, = ax.plot([], [], [], color=PATH, lw=3.5)
    drop, = ax.plot([], [], [], color=MUTED, lw=0.8, ls=":")
    balloon, = ax.plot([], [], [], "o", color="white", ms=13, mec=PATH, mew=2)

    def panel(rect, values, color, title):
        p = fig.add_axes(rect, facecolor=BG)
        p.plot(t / 3600, values, color=GRID, lw=2)
        p.set_xlim(0, t[-1] / 3600)
        p.margins(y=0.12)
        p.set_title(title, loc="left", color=INK, fontsize=12)
        p.tick_params(colors=MUTED, length=0, labelsize=9)
        for s in p.spines.values():
            s.set_visible(False)
        p.spines["bottom"].set(visible=True, color=GRID)
        return p, p.plot([], [], color=color, lw=2.5)[0]

    _, alt_line = panel([0.68, 0.56, 0.28, 0.27], h, PATH, "Altitude [km]")
    p2, en_line = panel([0.68, 0.13, 0.28, 0.27], e, ENERGY, "Pump energy [MJ]")
    p2.set_xlabel("time [h]", color=MUTED, fontsize=9)
    clock = fig.text(0.68, 0.92, "", color=INK, fontsize=14, family="monospace")

    frames = []
    for k in list(range(a.frames)) + [a.frames - 1] * 12:
        trail.set_data_3d(x[:k + 1], y[:k + 1], h[:k + 1])
        drop.set_data_3d([x[k]] * 2, [y[k]] * 2, [lo, h[k]])
        balloon.set_data_3d([x[k]], [y[k]], [h[k]])
        alt_line.set_data(t[:k + 1] / 3600, h[:k + 1])
        en_line.set_data(t[:k + 1] / 3600, e[:k + 1])
        clock.set_text(f"t = {t[k] / 3600:4.2f} h")
        fig.canvas.draw()
        frames.append(Image.fromarray(np.asarray(fig.canvas.buffer_rgba())[..., :3]))
    palette = frames[a.frames // 2].quantize(96)
    frames = [f.quantize(palette=palette, dither=Image.Dither.NONE) for f in frames]
    frames[0].save(a.out, save_all=True, append_images=frames[1:], duration=80, loop=0)
    print(f"[viz] {a.out}")


if __name__ == "__main__":
    main()
