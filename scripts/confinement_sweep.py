#!/usr/bin/env python3
"""Matrix confinement sweep on the confluent slit cyst.

The cells are held confluent at Gamma = 0.0016 and the lumen at Pi = 0. Two groups vary:

    X      = E h / gamma_ap      how stiff the matrix is against the tension it opposes
    Lambda = gamma_lat / gamma_ap  the tension ratio, which only has something to pull on
                                   once the cells are pressed together

    python3 scripts/confinement_sweep.py           write the decks and print the cost
    python3 scripts/confinement_sweep.py --run     write them and run them in turn
"""

import argparse, os, subprocess, sys, time

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
template = os.path.join(root, "parameters", "packing", "G0.0016_P+00.xml")

GAMMA_AP = 1.0e-3
H_ECM = 1.0e-7
ZETA = 1.0e-2
L_MIN = 3.0e-7
DT_REF = 1.0e-8
X = [1.0, 10.0, 100.0, 1000.0]
LAMBDA = [0.10, 0.50, 0.90]


def time_step(young):
    """A fifth of the explicit limit of the stiffest matrix edge, 2 zeta l_min / (E h) [s]."""
    return min(DT_REF, 0.2 * 2.0 * ZETA * L_MIN / (young * H_ECM))


def deck(x, lam):
    young = x * GAMMA_AP / H_ECM
    glat = lam * GAMMA_AP
    dt = time_step(young)
    name = "X%04d_L%03d" % (round(x), round(lam * 100))
    text = open(template).read()
    text = text.replace("../simulation_results/packing/G0.0016_P+00",
                        "../simulation_results/confinement/" + name)
    text = text.replace("<young_modulus>10000</young_modulus>",
                        "<young_modulus>%.6g</young_modulus>" % young)
    text = text.replace("<surface_tension>0.0005</surface_tension>",
                        "<surface_tension>%.6g</surface_tension>" % glat)
    text = text.replace("<time_step>1e-08</time_step>", "<time_step>%.3g</time_step>" % dt)
    return name, young, glat, text


parser = argparse.ArgumentParser()
parser.add_argument("--run", action="store_true")
parser.add_argument("--build", default=os.path.join(root, "build"))
args = parser.parse_args()

folder = os.path.join(root, "parameters", "confinement")
os.makedirs(folder, exist_ok=True)

rows = []
for x in X:
    for lam in LAMBDA:
        name, young, glat, text = deck(x, lam)
        with open(os.path.join(folder, name + ".xml"), "w") as f:
            f.write(text)
        rows.append((name, x, lam, young, glat))

print("%-14s %8s %8s %12s %12s %10s %10s" % ("run", "X", "Lambda", "E [Pa]", "g_lat [N/m]", "dt [s]", "steps"))
total = 0
for name, x, lam, young, glat in rows:
    dt = time_step(young); steps = int(1.5e-4 / dt); total += steps
    print("%-14s %8.0f %8.2f %12.3e %12.3e %10.2g %10d" % (name, x, lam, young, glat, dt, steps))
print("\n%d runs, %d steps in all, about %.0f s" % (len(rows), total, total / 2000.0))

if not args.run:
    sys.exit(0)

binary = os.path.join(args.build, "simucell2d")
if not os.path.exists(binary):
    sys.exit("no binary at %s, build it first" % binary)

for i, (name, x, lam, young, glat) in enumerate(rows, 1):
    print("\n=== %d/%d %s  X %.0f  Lambda %.2f ===" % (i, len(rows), name, x, lam), flush=True)
    start = time.time()
    proc = subprocess.run([binary, os.path.join(folder, name + ".xml")], cwd=args.build)
    print("wall %.1f s, exit code %d" % (time.time() - start, proc.returncode), flush=True)
    if proc.returncode != 0:
        sys.exit("run %s failed" % name)
