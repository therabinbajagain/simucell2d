#!/usr/bin/env python3
"""Lumen only depletion sweep: ten runs over the bending group.

The outline is a single lumen with no line tension. Its perimeter is held by the
perimeter spring and its target area is depleted at a constant rate, so the reduced
measure v = sqrt(4 pi A) / L falls from 1 towards about 0.43. Everything is held fixed
across the ten runs except the bending modulus, which is set by the group

    Lambda = l_b / l_min,    l_b = (kappa / dp) ** (1/3)

l_b is the length a bending modulus kappa sets against a pressure difference dp, and
l_min is the shortest edge the mesh keeps. Lambda below 1 means the fold width is the
mesh, above about 10 it is the outline.

The perimeter spring has to be stiff enough that the outline cannot escape the depletion
by shrinking as a circle. A circle resists a suction p with a tension p R, and the spring
gives a tension (K_L / L0) (L / L0 - 1), so holding the perimeter to one percent at the
highest suction a held outline reaches, about 5.5 kPa, needs
K_L = p R L0 / 0.01 = 2e-4 J. At 5e-6 J the perimeter yielded by up to 22 percent and
eight of the ten runs never deflated. A perfect circle also has nothing to buckle from but
round off, which in a second attempt left seven of ten outlines round at many times their
buckling pressure, so the outline starts with a two lobed ripple of one percent of the
radius. At a depletion rate of 1.2e-6 m^2/s the suction at a given shape was 10 to 400
times the buckling pressure and rose with the bending modulus, so the drag and not the
bending carried it. The rate is ten times lower here and the three stiffest outlines,
which cost the most steps, are left out. The time step of each run is the smaller of the
reference step and a fifth of the stability limit 2 zeta / (kappa / l_min ** 3), so the
stiffest runs stay stable without changing the damping.

    python3 scripts/depletion_sweep.py              write the decks and print the cost
    python3 scripts/depletion_sweep.py --run        write them and run them in turn
"""

import argparse
import math
import os
import subprocess
import sys
import time

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

# Fixed settings of the campaign
R0 = 8.0e-6          # starting radius of the lumen [m]
L_MIN = 3.0e-7       # shortest edge the mesh keeps [m]
K_BULK = 2.5e3       # bulk modulus of the lumen [Pa]
K_PERIMETER = 2.0e-4 # spring that holds the perimeter [J]
GAMMA = 0.0          # line tension of the lumen [N/m], zero by choice
DEPLETION = -1.2e-7  # rate of change of the target area [m^2/s]
DURATION = 1.5e-3    # simulated time [s]
SAMPLING = 2.0e-5    # time between two samples [s]
ZETA = 1.0e-2        # damping coefficient [N s/m^2]
DT_REF = 1.0e-8      # reference time step [s]
SEED = 0.01          # relative size of the two lobed ripple the outline starts with
K_SELF = 1.0e10      # self contact strength [N/m^3]
DELTA_SELF = 3.0e-7  # self contact cutoff [m]
DP = 2.5e3           # pressure difference the bending is measured against [Pa]

LAMBDA = [2.0, 3.0, 4.0, 5.5, 7.0, 8.5, 10.0]


def bending_modulus(lam):
    """kappa that puts the bending length at lam times the shortest edge [J]."""
    return DP * (lam * L_MIN) ** 3


def time_step(kappa):
    """Stable explicit step for the stiffest bending mode, capped at the reference step [s]."""
    if kappa <= 0.0:
        return DT_REF
    limit = 2.0 * ZETA * L_MIN ** 3 / kappa
    return min(DT_REF, 0.2 * limit)


def buckling_pressure(kappa):
    """Suction at which an inextensible ring buckles, from the classical result that the
    pressure opening mode n is (n^2 - 1) kappa / R^3. The lowest mode is 2, so a slow ramp
    always opens mode 2 first, at 3 kappa / R^3 [Pa]."""
    return 3.0 * kappa / R0 ** 3


def deck(lam):
    kappa = bending_modulus(lam)
    dt = time_step(kappa)
    name = "lam%05.2f" % lam
    return name, kappa, dt, """<?xml version="1.0"?>
<global_simulation_parameters>
    <output_mesh_folder_path>../simulation_results/depletion_sweep/{name}</output_mesh_folder_path>
    <initial_geometry>lumen</initial_geometry>
    <geometry_lumen_radius>{R0:g}</geometry_lumen_radius>
    <geometry_seed_amplitude>{seed:g}</geometry_seed_amplitude>
    <geometry_seed_mode>2</geometry_seed_mode>
    <geometry_with_lumen>1</geometry_with_lumen>
    <geometry_with_ecm>0</geometry_with_ecm>
    <fixed_face_types>1</fixed_face_types>
    <enable_remeshing>1</enable_remeshing>
    <contact_model_index>0</contact_model_index>
    <dynamic_model_index>1</dynamic_model_index>
</global_simulation_parameters>
<numerical_parameters>
    <damping_coefficient>{zeta:g}</damping_coefficient>
    <simulation_duration>{duration:g}</simulation_duration>
    <sampling_period>{sampling:g}</sampling_period>
    <time_step>{dt:.3g}</time_step>
    <min_edge_length>{lmin:g}</min_edge_length>
    <contact_cutoff_adhesion>5e-7</contact_cutoff_adhesion>
    <contact_cutoff_repulsion>5e-7</contact_cutoff_repulsion>
    <statistics_period>50</statistics_period>
</numerical_parameters>
<cell_types>
    <cell_type>
        <cell_type_name>lumen</cell_type_name>
        <cell_mass_density>1.0e3</cell_mass_density>
        <cell_bulk_modulus>{kbulk:g}</cell_bulk_modulus>
        <max_inner_pressure>inf</max_inner_pressure>
        <avg_growth_rate>{depletion:g}</avg_growth_rate>
        <target_isoperimetric_ratio>0</target_isoperimetric_ratio>
        <area_elasticity_modulus>{kper:g}</area_elasticity_modulus>
        <min_vol>1e-14</min_vol>
        <bending_max_angle>180</bending_max_angle>
        <self_repulsion_strength>{kself:g}</self_repulsion_strength>
        <self_contact_cutoff>{delta:g}</self_contact_cutoff>
        <face_types>
            <face_type>
                <global_face_id>4</global_face_id>
                <face_type_name>lumen_face</face_type_name>
                <adherence_strength>0</adherence_strength>
                <repulsion_strength>5e9</repulsion_strength>
                <surface_tension>{gamma:g}</surface_tension>
                <bending_modulus>{kappa:.4g}</bending_modulus>
            </face_type>
        </face_types>
    </cell_type>
</cell_types>
""".format(name=name, R0=R0, zeta=ZETA, duration=DURATION, sampling=SAMPLING, dt=dt, lmin=L_MIN,
           kbulk=K_BULK, depletion=DEPLETION, kper=K_PERIMETER, kself=K_SELF, delta=DELTA_SELF,
           gamma=GAMMA, kappa=kappa, seed=SEED)


parser = argparse.ArgumentParser()
parser.add_argument("--run", action="store_true", help="run the decks after writing them")
parser.add_argument("--build", default=os.path.join(root, "build"), help="directory holding the binary")
args = parser.parse_args()

folder = os.path.join(root, "parameters", "depletion_sweep")
os.makedirs(folder, exist_ok=True)

rows = []
for lam in LAMBDA:
    name, kappa, dt, text = deck(lam)
    path = os.path.join(folder, name + ".xml")
    with open(path, "w") as f:
        f.write(text)
    rows.append((name, lam, kappa, dt, int(DURATION / dt)))

mesh_limit = 2.0 * math.pi * R0 / (4.0 * L_MIN)  # four nodes are needed to draw one lobe
print("%-10s %8s %12s %10s %10s %12s" % ("run", "Lambda", "kappa [J]", "dt [s]", "p_c [Pa]", "steps"))
for name, lam, kappa, dt, steps in rows:
    print("%-10s %8.2f %12.3e %10.1e %10.1f %12d" % (name, lam, kappa, dt, buckling_pressure(kappa), steps))
print("every run should buckle into mode 2 once the suction passes p_c, and at a given v the")
print("shape of an inextensible ring does not depend on kappa, so what the sweep measures is")
print("the smallest Lambda whose shape is set by bending and not by the mesh, which can draw")
print("at most %.0f lobes at this edge length" % mesh_limit)
total = sum(r[4] for r in rows)
print("total %d steps, about %.0f s of wall time at the measured 12500 steps per second" % (total, total / 12500.0))
print("decks in parameters/depletion_sweep/")

if not args.run:
    sys.exit(0)

binary = os.path.join(args.build, "simucell2d")
if not os.path.exists(binary):
    sys.exit("no binary at %s, build it first" % binary)

for name, lam, kappa, dt, steps in rows:
    print("\n=== %s, Lambda %.2f, kappa %.3e J, dt %.1e s ===" % (name, lam, kappa, dt), flush=True)
    start = time.time()
    proc = subprocess.run([binary, os.path.join(folder, name + ".xml")], cwd=args.build)
    print("wall %.1f s, exit code %d" % (time.time() - start, proc.returncode), flush=True)
    if proc.returncode != 0:
        sys.exit("run %s failed" % name)
