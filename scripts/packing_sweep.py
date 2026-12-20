#!/usr/bin/env python3
"""Cell packing sweep on the slit cyst: does the tissue fill the space, and does the slit hold.

The tension ratio is held at Lambda = 0.5 and the matrix at X = 1. Two groups vary:

    Gamma = gamma_ap / (K_cell R_cell)   how far a cell's own tension compresses it. A cell
                                          loses about a fraction Gamma of its area, so above
                                          roughly 0.01 the cells shrink away from each other
                                          and the junction angle governs almost nothing
    Pi    = p0 R / gamma_ap               how hard the lumen presses on its own faces

The lumen is given a bending modulus this time, kappa = dp (5 l_min)^3 with dp the tension
scale gamma_ap / R_cell, so its fold length is about five edges and it cannot crumple at the
mesh scale when the cells squeeze it.

    python3 scripts/packing_sweep.py           write the decks and print the cost
    python3 scripts/packing_sweep.py --run     write them and run them in turn
"""

import argparse
import os
import subprocess
import sys
import time

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
template = os.path.join(root, "parameters", "slit_balance", "L050_P+00_X01.xml")

GAMMA_AP = 1.0e-3
R_CELL = 2.5e-6
R_SLIT = 2.0e-6
L_MIN = 3.0e-7
GAMMA = [0.16, 0.05, 0.016, 0.005, 0.0016]
PI = [-0.25, 0.0, 0.25]
KAPPA_LUMEN = (GAMMA_AP / R_CELL) * (5.0 * L_MIN) ** 3


def deck(g, pi):
    k_cell = GAMMA_AP / (g * R_CELL)
    p0 = pi * GAMMA_AP / R_SLIT
    name = "G%06.4f_P%+03d" % (g, round(pi * 100))
    text = open(template).read()
    text = text.replace("../simulation_results/slit_balance/L050_P+00_X01",
                        "../simulation_results/packing/" + name)
    # the cell bulk modulus is the first one in the file, the lumen's is the second
    text = text.replace("<cell_bulk_modulus>2500</cell_bulk_modulus>",
                        "<cell_bulk_modulus>%.6g</cell_bulk_modulus>" % k_cell, 1)
    text = text.replace("<initial_pressure>0</initial_pressure>",
                        "<initial_pressure>%.6g</initial_pressure>" % p0, 1)
    # give the lumen a fold length of about five edges
    text = text.replace("""                <face_type_name>lumen_face</face_type_name>
                <adherence_strength>0</adherence_strength>
                <repulsion_strength>5e9</repulsion_strength>
                <surface_tension>0</surface_tension>
                <bending_modulus>0</bending_modulus>""",
                        """                <face_type_name>lumen_face</face_type_name>
                <adherence_strength>0</adherence_strength>
                <repulsion_strength>5e9</repulsion_strength>
                <surface_tension>0</surface_tension>
                <bending_modulus>%.4g</bending_modulus>""" % KAPPA_LUMEN)
    return name, k_cell, p0, text


parser = argparse.ArgumentParser()
parser.add_argument("--run", action="store_true")
parser.add_argument("--build", default=os.path.join(root, "build"))
args = parser.parse_args()

folder = os.path.join(root, "parameters", "packing")
os.makedirs(folder, exist_ok=True)

rows = []
for g in GAMMA:
    for pi in PI:
        name, k_cell, p0, text = deck(g, pi)
        with open(os.path.join(folder, name + ".xml"), "w") as f:
            f.write(text)
        rows.append((name, g, pi, k_cell, p0))

print("lumen bending modulus %.3e J, fold length about five edges" % KAPPA_LUMEN)
print("%-16s %8s %7s %12s %9s %12s" % ("run", "Gamma", "Pi", "K_cell [Pa]", "p0 [Pa]", "area loss"))
for name, g, pi, k_cell, p0 in rows:
    print("%-16s %8.4f %7.2f %12.3e %9.1f %11.1f %%" % (name, g, pi, k_cell, p0, 100 * g))
print("\n%d runs, about %.0f s in all" % (len(rows), len(rows) * 5.2))

if not args.run:
    sys.exit(0)

binary = os.path.join(args.build, "simucell2d")
if not os.path.exists(binary):
    sys.exit("no binary at %s, build it first" % binary)

for i, (name, g, pi, k_cell, p0) in enumerate(rows, 1):
    print("\n=== %d/%d %s  Gamma %.4f  Pi %+.2f ===" % (i, len(rows), name, g, pi), flush=True)
    start = time.time()
    proc = subprocess.run([binary, os.path.join(folder, name + ".xml")], cwd=args.build)
    print("wall %.1f s, exit code %d" % (time.time() - start, proc.returncode), flush=True)
    if proc.returncode != 0:
        sys.exit("run %s failed" % name)
