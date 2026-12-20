#!/usr/bin/env python3
"""Panel for the cell packing sweep on the slit cyst.

    python3 scripts/plot_packing.py [--results DIR] [--out DIR]

Gamma = gamma_ap / (K_cell R_cell) is how far a cell's own tension compresses it, so a cell
keeps about exp(-Gamma) of its target area. Pi = p0 R / gamma_ap is the lumen pressure.
Writes panel_packing.png.
"""

import argparse, glob, importlib.util, math, os, csv
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("pslit", os.path.join(HERE, "plot_slit_balance.py"))
P = importlib.util.module_from_spec(spec); spec.loader.exec_module(P)

BASE, SMALL, TICK = 9, 8, 7
GAMMA = [0.16, 0.05, 0.016, 0.005, 0.0016]
PI = [-0.25, 0.0, 0.25]
MARK = {-0.25: "v", 0.0: "o", 0.25: "^"}
name_of = lambda g, pi: "G%06.4f_P%+03d" % (g, round(pi * 100))
COLOUR = {0: "#d62728", 1: "#1f77b4", 2: "#2ca02c", 3: "#7f7f7f", 4: "#9467bd"}


def style():
    plt.rcParams.update({
        "font.size": BASE, "axes.labelsize": BASE, "axes.titlesize": BASE,
        "legend.fontsize": SMALL, "xtick.labelsize": TICK, "ytick.labelsize": TICK,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlelocation": "left", "axes.titleweight": "regular",
        "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
        "figure.dpi": 150, "savefig.dpi": 400, "savefig.bbox": "tight",
        "pdf.fonttype": 42, "ps.fonttype": 42})


def panel_letter(ax, letter):
    ax.text(-0.2, 1.02, letter, transform=ax.transAxes, fontsize=BASE + 1,
            fontweight="bold", ha="left", va="bottom")


def load(results):
    data = {}
    for g in GAMMA:
        for pi in PI:
            run = name_of(g, pi)
            files = sorted(glob.glob(os.path.join(results, run, "result_*.vtk")),
                           key=lambda p: int(p.rsplit("_", 1)[1][:-4]))
            rs = P.rings(files[-1])
            cells = [r for r in rs if r["kind"] == 0]
            lum = [r for r in rs if r["kind"] == 2]
            length, thick = P.slit_shape(lum[0]["pts"]) if lum else (float("nan"),) * 2
            rows = list(csv.DictReader(open(os.path.join(results, run, "body_statistics.csv"))))
            it = max(int(r["iteration"]) for r in rows)
            cc = [r for r in rows if int(r["iteration"]) == it and int(r["kind"]) == 0]
            ratio = sum(float(r["area"]) for r in cc) / sum(float(r["target_area"]) for r in cc)
            stat = list(csv.DictReader(open(os.path.join(results, run, "simulation_statistics.csv"))))[-1]
            span = max(abs(c["pts"][:, 0].mean()) for c in cells)
            sheet = [c for c in cells if abs(c["pts"][:, 0].mean()) < 0.6 * span]
            data[(g, pi)] = dict(circ=float(np.mean([P.circularity(c["pts"]) for c in sheet])),
                                 circ_all=float(np.mean([P.circularity(c["pts"]) for c in cells])),
                                 thick=thick * 1e6, length=length * 1e6, ratio=ratio,
                                 spring=float(stat["spring_energy"]), rings=rs)
    return data


def draw(data, out):
    style()
    fig, axes = plt.subplots(2, 2, figsize=(7.0, 5.8))
    (a, b), (c, d) = axes
    g = np.array(GAMMA)

    grid = np.logspace(math.log10(g.min() / 2), math.log10(g.max() * 2), 100)
    a.plot(grid, np.exp(-grid), color="#6B6B6B", lw=1.0, ls="--")
    a.text(g.min(), math.exp(-g.min()) - 0.02, "exp(-$\\Gamma$)", color="#6B6B6B",
           fontsize=SMALL, ha="left", va="top")
    for pi in PI:
        a.plot(g, [data[(gg, pi)]["ratio"] for gg in GAMMA], MARK[pi], ms=4, lw=1.0,
               color="#1f4e79", linestyle="-")
    a.set_xscale("log")
    a.set_xlabel("$\\Gamma$ = tension over cell stiffness")
    a.set_ylabel("area kept, A / A$_0$")
    a.set_title("A cell keeps what the group predicts")
    a.margins(0.08)
    panel_letter(a, "a")

    for pi in PI:
        b.plot(g, [data[(gg, pi)]["circ"] for gg in GAMMA], MARK[pi], ms=4, lw=1.0,
               color="#1f4e79", linestyle="-")
    b.axhline(0.766, color="#6B6B6B", lw=0.8, ls=":")
    b.text(g.max(), 0.772, "as built ", color="#6B6B6B", fontsize=SMALL, ha="right", va="bottom")
    b.set_xscale("log"); b.set_ylim(0.74, 1.0)
    b.set_xlabel("$\\Gamma$"); b.set_ylabel("circularity of the sheet cells")
    b.set_title("Sheet cells stay round whatever the stiffness")
    b.margins(0.08)
    panel_letter(b, "b")

    for pi in PI:
        c.plot(g, [data[(gg, pi)]["spring"] for gg in GAMMA], MARK[pi], ms=4, lw=1.0,
               color="#1f4e79", linestyle="-")
    c.set_xscale("log"); c.set_yscale("log")
    c.set_xlabel("$\\Gamma$"); c.set_ylabel("matrix stretch energy [J/m]")
    c.set_title("The matrix takes load as the cells stop shrinking")
    c.margins(0.08)
    panel_letter(c, "c")

    step_x, step_y = 3.8e-5, 2.1e-5
    for i, gg in enumerate(GAMMA):
        for j, pi in enumerate(PI):
            rs = data[(gg, pi)]["rings"]
            centre = np.vstack([r["pts"] for r in rs]).mean(axis=0)
            for r in rs:
                p = r["pts"] - centre
                xx = j * step_x + p[:, 0]; yy = -i * step_y + p[:, 1]
                col = COLOUR.get(4 if r["kind"] == 2 else (3 if r["kind"] == 1 else 2), "#000000")
                d.plot(np.append(xx, xx[0]), np.append(yy, yy[0]), color=col, lw=0.5)
            if i == 0:
                d.text(j * step_x, 1.3e-5, "$\\Pi$ = %+.2f" % pi, ha="center", fontsize=SMALL)
        d.text(-5.6e-5, -i * step_y, "$\\Gamma$ = %.4g" % gg, ha="left", va="center", fontsize=SMALL)
    d.set_aspect("equal"); d.axis("off")
    d.set_title("Final shapes")
    panel_letter(d, "d")

    fig.tight_layout()
    path = os.path.join(out, "panel_packing.png")
    fig.savefig(path)
    return fig, path


def main():
    root = os.path.dirname(HERE)
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(root, "simulation_results", "packing"))
    ap.add_argument("--out", default=os.path.join(root, "doc"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    fig, path = draw(load(args.results), args.out)
    print("wrote " + path)


if __name__ == "__main__":
    main()
