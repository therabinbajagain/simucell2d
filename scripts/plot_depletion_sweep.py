#!/usr/bin/env python3
"""Panels for the lumen only depletion sweep.

    python3 scripts/plot_depletion_sweep.py [--results DIR] [--out DIR]

Reads every run folder named lam*.* under the results directory, which holds the
statistics table and the outline files that simucell2d wrote, and saves three panels:

    panel_A_path.png      how the outline followed the depletion
    panel_B_fold.png      what set the fold scale
    panel_C_energy.png    where the energy went

Symbols
    v        reduced measure, sqrt(4 pi A) / L, one for a circle   [-]
    A, L     area and perimeter of the outline                     [m^2], [m]
    p        pressure inside the lumen                             [Pa]
    kappa    bending modulus                                       [J]
    Lambda   bending length over the shortest edge, (kappa/dp)^(1/3) / l_min  [-]
    p_c      pressure at which an inextensible ring buckles, 3 kappa / R^3    [Pa]
"""

import argparse
import csv
import glob
import math
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

L_MIN, R0, DP = 3.0e-7, 8.0e-6, 2.5e3   # settings held across the sweep

BASE, SMALL, TICK = 9, 8, 7


def style():
    """Open frame, outward ticks, three text sizes, tight high resolution saving."""
    plt.rcParams.update({
        "font.size": BASE, "axes.labelsize": BASE, "axes.titlesize": BASE,
        "legend.fontsize": SMALL, "xtick.labelsize": TICK, "ytick.labelsize": TICK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "xtick.direction": "out", "ytick.direction": "out",
        "legend.frameon": False, "figure.dpi": 150,
        "savefig.dpi": 400, "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42,
    })


def plain_ticks(ax, values):
    """Tick labels as the numbers themselves on a log axis."""
    show = [v for i, v in enumerate(values) if i % max(1, len(values) // 5) == 0]
    ax.set_xticks(show, ["%g" % v for v in show], minor=False)
    ax.set_xticks([], minor=True)


def panel_letter(ax, letter):
    ax.text(-0.18, 1.02, letter, transform=ax.transAxes, fontsize=BASE + 1,
            fontweight="bold", ha="left", va="bottom")


def read_stats(folder):
    rows = list(csv.DictReader(open(os.path.join(folder, "simulation_statistics.csv"))))
    keys = ("t", "A", "L", "v", "p", "bend", "per", "pres", "self", "pen", "nodes")
    out = {k: [] for k in keys}
    for r in rows:
        A, L = float(r["lumen_area"]), float(r["lumen_perimeter"])
        if A <= 0 or L <= 0:
            continue
        out["t"].append(float(r["time"])); out["A"].append(A); out["L"].append(L)
        out["v"].append(math.sqrt(4 * math.pi * A) / L)
        out["p"].append(float(r["lumen_pressure"]))
        out["bend"].append(float(r["bending_energy"]))
        out["per"].append(float(r["perimeter_energy"]))
        out["pres"].append(float(r["pressure_energy"]))
        out["self"].append(float(r["self_contact_energy"]))
        out["pen"].append(float(r["self_contact_penetration"]))
        out["nodes"].append(int(r["n_nodes"]))
    return {k: np.array(v) for k, v in out.items()}


def read_outline(path):
    txt = open(path).read().split("\n")
    i = next(k for k, l in enumerate(txt) if l.startswith("POINTS"))
    n = int(txt[i].split()[1])
    return np.array([[float(x) for x in txt[i + 1 + k].split()[:2]] for k in range(n)])


def frames(folder):
    files = glob.glob(os.path.join(folder, "result_*.vtk"))
    return sorted(files, key=lambda p: int(p.rsplit("_", 1)[1][:-4]))


def dominant_mode(pts, samples=256):
    """Lobe count and its amplitude relative to the mean radius, from the radius
    about the centroid resampled evenly in arc length."""
    c = pts.mean(axis=0)
    r = np.linalg.norm(pts - c, axis=1)
    closed = np.vstack([pts, pts[:1]])
    s = np.concatenate([[0.0], np.cumsum(np.linalg.norm(np.diff(closed, axis=0), axis=1))])
    u = np.interp(np.linspace(0.0, s[-1], samples, endpoint=False), s[:-1], r, period=s[-1])
    spectrum = np.abs(np.fft.rfft(u - u.mean())) * 2.0 / samples
    m = int(np.argmax(spectrum[2:]) + 2)
    return m, spectrum[m] / u.mean(), samples // 2


def load(results):
    runs = []
    for folder in sorted(glob.glob(os.path.join(results, "lam*"))):
        if not os.path.isfile(os.path.join(folder, "simulation_statistics.csv")):
            continue
        lam = float(os.path.basename(folder)[3:])
        d = read_stats(folder)
        if d["t"].size == 0:
            continue
        kappa = DP * (lam * L_MIN) ** 3
        pts = read_outline(frames(folder)[-1])
        mode, amp, noise_mode = dominant_mode(pts)
        hit = np.flatnonzero(d["self"] > 0)
        runs.append(dict(
            lam=lam, kappa=kappa, p_c=3.0 * kappa / R0 ** 3, d=d, outline=pts,
            L0=d["L"][0], Lerr=np.max(np.abs(d["L"] - d["L"][0]) / d["L"][0]) * 100,
            mode=mode, amp=amp, noise_mode=noise_mode,
            v_contact=d["v"][hit[0]] if hit.size else np.nan,
            pen=d["pen"].max() / L_MIN, nodes=int(d["nodes"][-1])))
    return sorted(runs, key=lambda r: r["lam"])


def ramp(runs):
    """One colour per run, dark for stiff bending, with the labels for the ends."""
    cmap = plt.get_cmap("viridis")
    lo, hi = math.log10(runs[0]["lam"]), math.log10(runs[-1]["lam"])
    return [cmap(0.85 - 0.75 * (math.log10(r["lam"]) - lo) / max(hi - lo, 1e-9)) for r in runs]


def panel_a(runs, colors):
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6))
    (a, b), (c, d) = axes

    for r, col in zip(runs, colors):
        a.plot(r["d"]["t"] * 1e6, r["d"]["v"], color=col, lw=1.2)
    a.set_xlabel("time [us]"); a.set_ylabel("reduced measure v")
    deflated = [r["lam"] for r in runs if r["d"]["v"][-1] < 0.6]
    a.set_title("Every run deflates" if len(deflated) == len(runs) else
                ("No run deflates" if not deflated else
                 "Only $\\Lambda$ up to %g deflate" % max(deflated)))
    a.margins(0.04)
    bar = fig.colorbar(plt.cm.ScalarMappable(norm=matplotlib.colors.LogNorm(runs[0]["lam"], runs[-1]["lam"]),
                                             cmap=matplotlib.colors.ListedColormap(colors)), ax=a, pad=0.02)
    bar.set_label("$\\Lambda$", fontsize=BASE)
    bar.ax.tick_params(labelsize=TICK)
    panel_letter(a, "a")

    for r, col in zip(runs, colors):
        b.plot(r["d"]["v"], np.abs(r["d"]["L"] - r["L0"]) / r["L0"] * 100, color=col, lw=1.2)
    b.axhline(1.0, color="#6B6B6B", lw=0.8, ls="--")
    b.text(0.98, 1.2, "1 % target", color="#6B6B6B", fontsize=SMALL, ha="right", va="bottom",
           transform=b.get_yaxis_transform())
    b.set_xlabel("reduced measure v"); b.set_ylabel("perimeter error [%]")
    b.set_title("The perimeter spring yields")
    b.invert_xaxis(); b.margins(0.04)
    panel_letter(b, "b")

    for r, col in zip(runs, colors):
        c.plot(r["d"]["v"], -r["d"]["p"], color=col, lw=1.2)
    for r, col in zip(runs, colors):
        c.plot([r["d"]["v"][-1]], [r["p_c"]], marker="o", ms=3, mfc="none", color=col, lw=0)
    c.set_yscale("log")
    c.set_xlabel("reduced measure v")
    c.set_ylabel("suction  -p [Pa],  rings $3\\kappa/R^3$")
    c.set_title("Suction against the buckling pressure")
    c.set_ylim(min(r["p_c"] for r in runs) / 3.0,
               max(float(np.max(-r["d"]["p"])) for r in runs) * 3.0)
    c.invert_xaxis(); c.margins(0.04)
    panel_letter(c, "c")

    cols = 5
    for k, (r, col) in enumerate(zip(runs, colors)):
        pts = r["outline"] - r["outline"].mean(axis=0)
        x = (k % cols) * 2.4e-5 + pts[:, 0]
        y = -(k // cols) * 3.2e-5 + pts[:, 1]
        d.plot(np.append(x, x[0]), np.append(y, y[0]), color=col, lw=1.0)
        d.text((k % cols) * 2.4e-5, -(k // cols) * 3.2e-5 - 1.1e-5,
               "$\\Lambda$ = %g" % r["lam"], ha="center", va="top", fontsize=SMALL)
    d.set_aspect("equal"); d.axis("off")
    d.set_title("Final outlines, t = 0.15 ms")
    panel_letter(d, "d")

    fig.tight_layout()
    return fig


def panel_b(runs, colors):
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6))
    (a, b), (c, d) = axes
    lam = np.array([r["lam"] for r in runs])

    a.plot(lam, [r["mode"] for r in runs], marker="o", ms=4, lw=1.2, color="#1f4e79")
    a.axhline(runs[0]["noise_mode"], color="#B03A2E", lw=1.0, ls="--")
    a.text(lam[0], runs[0]["noise_mode"] * 0.78, "mesh noise, half the nodes",
           color="#B03A2E", fontsize=SMALL, va="top")
    a.axhline(2, color="#6B6B6B", lw=1.0, ls=":")
    a.text(lam[-1], 2.2, "mode 2", color="#6B6B6B", fontsize=SMALL, ha="right", va="bottom")
    a.set_xscale("log"); a.set_yscale("log")
    plain_ticks(a, lam)
    a.set_xlabel("$\\Lambda$ = bending length / shortest edge")
    a.set_ylabel("dominant lobe count")
    a.set_title("Stiff runs report mesh noise, not a fold")
    a.margins(0.08)
    panel_letter(a, "a")

    b.plot(lam, [r["amp"] for r in runs], marker="o", ms=4, lw=1.2, color="#1f4e79")
    b.set_xscale("log"); b.set_yscale("log")
    plain_ticks(b, lam)
    b.set_xlabel("$\\Lambda$"); b.set_ylabel("lobe amplitude / mean radius")
    b.set_title("The fold dies out between $\\Lambda$ = 3 and 7")
    b.margins(0.08)
    panel_letter(b, "b")

    vc = np.array([r["v_contact"] for r in runs])
    got = np.isfinite(vc)
    c.plot(lam[got], vc[got], marker="o", ms=4, lw=1.2, color="#1f4e79")
    if (~got).any():
        c.text(0.02, 0.04, "no self contact in %d of %d runs" % ((~got).sum(), len(runs)),
               transform=c.transAxes, color="#6B6B6B", fontsize=SMALL)
    c.set_xscale("log")
    plain_ticks(c, lam)
    c.set_xlabel("$\\Lambda$"); c.set_ylabel("v at the first self contact")
    c.set_title("Self contact only where the outline folded")
    c.margins(0.08)
    panel_letter(c, "c")

    for r, col in zip(runs, colors):
        if r["d"]["pen"].max() <= 0:
            continue
        d.plot(r["d"]["v"], r["d"]["pen"] / L_MIN, color=col, lw=1.2)
    d.axhline(1.0, color="#6B6B6B", lw=0.8, ls="--")
    d.text(0.98, 0.92, "one edge length", color="#6B6B6B", fontsize=SMALL,
           ha="right", transform=d.get_yaxis_transform())
    d.set_xlabel("reduced measure v"); d.set_ylabel("penetration / shortest edge")
    d.set_title("Self contact holds the fold open")
    d.invert_xaxis(); d.margins(0.04)
    panel_letter(d, "d")

    fig.tight_layout()
    return fig


def panel_c(runs, colors):
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6))
    terms = (("bend", "Bending"), ("per", "Perimeter spring"),
             ("pres", "Pressure"), ("self", "Self contact"))
    for ax, (key, title), letter in zip(axes.ravel(), terms, "abcd"):
        top = max((float(np.abs(r["d"][key]).max()) for r in runs), default=0.0)
        if top <= 0:
            ax.set_axis_off(); continue
        floor = top * 1e-6
        for r, col in zip(runs, colors):
            y = np.abs(r["d"][key])
            if y.max() <= 0:
                continue
            ax.plot(r["d"]["v"], np.maximum(y, floor), color=col, lw=1.2)
        ax.set_yscale("log")
        ax.set_ylim(floor, top * 2.0)
        ax.set_xlabel("reduced measure v")
        ax.set_ylabel("energy [J/m]")
        ax.set_title(title)
        ax.invert_xaxis(); ax.margins(0.04)
        panel_letter(ax, letter)
    fig.tight_layout()
    return fig


def build(results):
    style()
    runs = load(results)
    if not runs:
        raise SystemExit("no run folders named lam* under " + results)
    colors = ramp(runs)
    return runs, {"panel_A_path.png": panel_a(runs, colors),
                  "panel_B_fold.png": panel_b(runs, colors),
                  "panel_C_energy.png": panel_c(runs, colors)}


def main():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    parser = argparse.ArgumentParser()
    parser.add_argument("--results", default=os.path.join(here, "simulation_results", "depletion_sweep"))
    parser.add_argument("--out", default=os.path.join(here, "doc"))
    args = parser.parse_args()

    runs, figs = build(args.results)
    os.makedirs(args.out, exist_ok=True)
    print("%-9s %5s %9s %7s %7s %6s %9s %9s" %
          ("run", "Lam", "p_c [Pa]", "v_end", "Lerr%", "mode", "amp/R", "v_contact"))
    for r in runs:
        print("lam%05.2f %5.1f %9.1f %7.3f %7.2f %6d %9.4f %9.3f" %
              (r["lam"], r["lam"], r["p_c"], r["d"]["v"][-1], r["Lerr"], r["mode"], r["amp"], r["v_contact"]))
    for name, fig in figs.items():
        path = os.path.join(args.out, name)
        fig.savefig(path)
        print("wrote " + path)


if __name__ == "__main__":
    main()
