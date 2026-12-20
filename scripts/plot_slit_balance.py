#!/usr/bin/env python3
"""One panel for the slit balance sweep.

    python3 scripts/plot_slit_balance.py [--results DIR] [--out DIR]

Reads the runs named L<Lambda>_P<Pi>_X<X> under the results directory and saves
panel_slit_balance.png: how the slit and the cells end up across the three groups.

Symbols
    Lambda  gamma_lat / gamma_ap, the tension ratio that sets the junction angle  [-]
    Pi      p0 R / gamma_ap, how hard the lumen presses on its own faces          [-]
    X       E h / gamma_ap, how stiffly the matrix confines the cyst              [-]
"""

import argparse, glob, math, os
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

BASE, SMALL, TICK = 9, 8, 7
LAM = [0.10, 0.25, 0.50, 0.75, 0.90]
PI = [-0.25, 0.0, 0.25]
X = [1.0, 10.0]
name_of = lambda lam, pi, x: "L%03d_P%+03d_X%02d" % (round(lam*100), round(pi*100), round(x))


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
    ax.text(-0.18, 1.02, letter, transform=ax.transAxes, fontsize=BASE + 1,
            fontweight="bold", ha="left", va="bottom")


def read_vtk(path):
    txt = open(path).read().split("\n")
    i = next(k for k, l in enumerate(txt) if l.startswith("POINTS")); n = int(txt[i].split()[1])
    pts = np.array([[float(v) for v in txt[i + 1 + k].split()[:2]] for k in range(n)])
    j = next(k for k, l in enumerate(txt) if l.startswith("LINES")); ne = int(txt[j].split()[1])
    seg = np.array([[int(v) for v in txt[j + 1 + k].split()[1:3]] for k in range(ne)])

    def sc(tag):
        k = next(kk for kk, l in enumerate(txt) if l.startswith("SCALARS " + tag))
        vals, kk = [], k + 2
        while len(vals) < ne:
            vals += [int(float(v)) for v in txt[kk].split()]; kk += 1
        return np.array(vals)
    return pts, seg, sc("edge_type"), sc("body_id"), sc("body_kind")


def rings(path):
    pts, seg, etype, bid, bkind = read_vtk(path)
    out = []
    for b in np.unique(bid):
        m = bid == b
        idx = np.unique(seg[m].ravel())
        out.append(dict(kind=int(bkind[m][0]), pts=pts[idx.min():idx.max() + 1], etype=etype[m]))
    return out


def circularity(p):
    q = np.vstack([p, p[:1]])
    per = np.linalg.norm(np.diff(q, axis=0), axis=1).sum()
    area = 0.5 * abs(np.sum(q[:-1, 0] * q[1:, 1] - q[1:, 0] * q[:-1, 1]))
    return 4 * math.pi * area / per ** 2


def slit_shape(p):
    """Length and the mean thickness over the middle half of the slit [m]."""
    x, y = p[:, 0], p[:, 1]
    length = x.max() - x.min()
    thick = []
    for xc in np.linspace(x.min() + 0.25 * length, x.max() - 0.25 * length, 25):
        near = np.abs(x - xc) < 0.03 * length
        if near.sum() >= 2:
            thick.append(y[near].max() - y[near].min())
    return length, (float(np.mean(thick)) if thick else float("nan"))


def last_frame(results, run):
    files = glob.glob(os.path.join(results, run, "result_*.vtk"))
    return sorted(files, key=lambda p: int(p.rsplit("_", 1)[1][:-4]))[-1]


def load(results):
    data, built = {}, None
    for lam in LAM:
        for pi in PI:
            for x in X:
                run = name_of(lam, pi, x)
                rs = rings(last_frame(results, run))
                cells = [r for r in rs if r["kind"] == 0]
                lum = [r for r in rs if r["kind"] == 2]
                lat = tot = 0.0
                for c in cells:
                    q = np.vstack([c["pts"], c["pts"][:1]])
                    L = np.linalg.norm(np.diff(q, axis=0), axis=1)
                    n = min(len(L), len(c["etype"]))
                    lat += L[:n][c["etype"][:n] == 1].sum(); tot += L[:n].sum()
                length, thick = slit_shape(lum[0]["pts"]) if lum else (float("nan"),) * 2
                data[(lam, pi, x)] = dict(circ=float(np.mean([circularity(c["pts"]) for c in cells])),
                                          lat=lat / tot, length=length, thick=thick, rings=rs)
                if built is None:
                    first = sorted(glob.glob(os.path.join(results, run, "result_*.vtk")),
                                   key=lambda p: int(p.rsplit("_", 1)[1][:-4]))[0]
                    rs0 = rings(first)
                    built = dict(circ=float(np.mean([circularity(c["pts"]) for c in rs0 if c["kind"] == 0])),
                                 thick=slit_shape([r for r in rs0 if r["kind"] == 2][0]["pts"])[1])
    return data, built


COLOUR = {0: "#d62728", 1: "#1f77b4", 2: "#2ca02c", 3: "#7f7f7f", 4: "#9467bd", 6: "#000000"}


def draw(data, built, out):
    style()
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.8))
    (a, b), (c, d) = axes
    cmap = plt.get_cmap("viridis")
    cols = [cmap(0.85 - 0.7 * i / max(len(LAM) - 1, 1)) for i in range(len(LAM))]

    for lam, col in zip(LAM, cols):
        for x, ls in zip(X, ("-", "--")):
            a.plot(PI, [data[(lam, pi, x)]["thick"] * 1e6 for pi in PI], ls, color=col, lw=1.2,
                   marker="o", ms=3)
    a.axhline(built["thick"] * 1e6, color="#6B6B6B", lw=0.8, ls=":")
    a.text(PI[0], built["thick"] * 1e6, " as built", color="#6B6B6B", fontsize=SMALL, va="bottom")
    a.set_xlabel("$\\Pi$ = lumen pressure over tension"); a.set_ylabel("slit thickness [um]")
    a.set_title("The lumen pressure sets the thickness")
    a.margins(0.08)
    panel_letter(a, "a")

    for pi, mk in zip(PI, ("v", "o", "^")):
        for x, fill in zip(X, ("full", "none")):
            b.plot(LAM, [data[(lam, pi, x)]["circ"] for lam in LAM], marker=mk, fillstyle=fill,
                   ms=4, lw=1.0, color="#1f4e79")
    b.axhline(built["circ"], color="#6B6B6B", lw=0.8, ls=":")
    b.text(LAM[-1], built["circ"], "as built ", color="#6B6B6B", fontsize=SMALL, ha="right", va="bottom")
    b.set_ylim(0.7, 1.02)
    b.set_xlabel("$\\Lambda$ = lateral over apical tension"); b.set_ylabel("cell circularity")
    b.set_title("The cells round whatever the tension ratio")
    b.margins(0.08)
    panel_letter(b, "b")

    for pi, mk in zip(PI, ("v", "o", "^")):
        for x, fill in zip(X, ("full", "none")):
            c.plot(LAM, [data[(lam, pi, x)]["lat"] for lam in LAM], marker=mk, fillstyle=fill,
                   ms=4, lw=1.0, color="#1f4e79")
    c.set_xlabel("$\\Lambda$"); c.set_ylabel("lateral share of the cell outline")
    c.set_title("Cell to cell contact does not grow either")
    c.set_ylim(0.0, 0.6)
    c.margins(0.08)
    panel_letter(c, "c")

    show_lam, show_pi, step = [0.10, 0.50, 0.90], PI, 4.2e-5
    for i, lam in enumerate(show_lam):
        for j, pi in enumerate(show_pi):
            rs = data[(lam, pi, 1.0)]["rings"]
            centre = np.vstack([r["pts"] for r in rs]).mean(axis=0)  # one centre for the whole cyst
            for r in rs:
                p = r["pts"] - centre
                xx = j * step + p[:, 0]; yy = -i * 2.2e-5 + p[:, 1]
                col = COLOUR.get(4 if r["kind"] == 2 else (3 if r["kind"] == 1 else 2), "#000000")
                d.plot(np.append(xx, xx[0]), np.append(yy, yy[0]), color=col, lw=0.6)
            if i == 0:
                d.text(j * step, 1.3e-5, "$\\Pi$ = %+.2f" % pi, ha="center", fontsize=SMALL)
        d.text(-4.6e-5, -i * 2.2e-5, "$\\Lambda$ = %.2f" % lam, ha="left", va="center", fontsize=SMALL)
    d.set_aspect("equal"); d.axis("off")
    d.set_title("Final shapes, stiff matrix left out")
    panel_letter(d, "d")

    fig.tight_layout()
    path = os.path.join(out, "panel_slit_balance.png")
    fig.savefig(path)
    return fig, path


def main():
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", default=os.path.join(here, "simulation_results", "slit_balance"))
    ap.add_argument("--out", default=os.path.join(here, "doc"))
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    data, built = load(args.results)
    fig, path = draw(data, built, args.out)
    print("wrote " + path)


if __name__ == "__main__":
    main()
