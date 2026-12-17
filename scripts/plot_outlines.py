#!/usr/bin/env python3
"""Draw one or more result files as a picture, coloured by the side label.

    python3 scripts/plot_outlines.py build/../simulation_results/cyst12/result_0.vtk \
        simulation_results/cyst12/result_52.vtk --out cyst.png

Side labels follow the deck: 0 apical, 1 lateral, 2 basal, 3 matrix, 4 lumen.
"""

import argparse
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COLOURS = {0: "#d62728", 1: "#1f77b4", 2: "#2ca02c", 3: "#7f7f7f", 4: "#9467bd", 6: "#000000"}
NAMES = {0: "apical", 1: "lateral", 2: "basal", 3: "matrix", 4: "lumen", 6: "wall"}


def read(path):
    with open(path) as f:
        tokens = f.read().split("\n")
    points, lines, types = [], [], []
    i = 0
    while i < len(tokens):
        t = tokens[i].split()
        if t and t[0] == "POINTS":
            n = int(t[1])
            i += 1
            while len(points) < n:
                v = tokens[i].split()
                points.append((float(v[0]), float(v[1])))
                i += 1
            continue
        if t and t[0] == "LINES":
            n = int(t[1])
            i += 1
            while len(lines) < n:
                v = tokens[i].split()
                lines.append((int(v[1]), int(v[2])))
                i += 1
            continue
        if t and t[0] == "SCALARS" and t[1] == "edge_type":
            i += 2
            while len(types) < len(lines):
                for v in tokens[i].split():
                    types.append(int(v))
                i += 1
            continue
        i += 1
    return points, lines, types


parser = argparse.ArgumentParser()
parser.add_argument("files", nargs="+")
parser.add_argument("--out", default="outlines.png")
args = parser.parse_args()

fig, axes = plt.subplots(1, len(args.files), figsize=(5.0 * len(args.files), 5.0))
if len(args.files) == 1:
    axes = [axes]

seen = {}
for ax, path in zip(axes, args.files):
    points, lines, types = read(path)
    for k, (a, b) in enumerate(lines):
        label = types[k] if k < len(types) else 0
        h, = ax.plot([points[a][0] * 1e6, points[b][0] * 1e6],
                     [points[a][1] * 1e6, points[b][1] * 1e6],
                     color=COLOURS.get(label, "#000000"), linewidth=1.2)
        seen.setdefault(label, h)
    ax.set_aspect("equal")
    ax.set_xlabel("x [um]")
    ax.set_ylabel("y [um]")
    ax.set_title(path.split("/")[-1])

order = sorted(seen)
axes[-1].legend([seen[k] for k in order], [NAMES.get(k, str(k)) for k in order], loc="upper right", fontsize=8)
fig.tight_layout()
fig.savefig(args.out, dpi=150)
print("wrote " + args.out)
