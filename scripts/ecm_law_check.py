#!/usr/bin/env python3
"""Matrix law check: a matrix ring inflated by a pressure, with no cells.

The ring is loaded directly by a pressure p that rises at a constant rate, through the
deck tag inflation_rate. Cutting the ring in half gives the tension it must carry, per
metre of depth,

    T = p R,    R = sqrt(A / pi)

and its stretch is lam = L / L0. One run per law gives the curve T against lam, to be
compared with the force of that law, f(lam). A small lumen sits inside the ring only
because the geometry needs one; it never touches the ring and carries no load.

Loading the ring through the spring contact with a growing lumen was tried first and
does not give the law back: the stretch of the ring becomes uneven and the load
overshoots, so the contact and not the law is what that set-up measures.

    python3 scripts/ecm_law_check.py              write the decks
    python3 scripts/ecm_law_check.py --run        write them and run them in turn
"""

import argparse
import os
import subprocess
import sys
import time

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

R0 = 4.0e-6        # radius of the idle lumen [m]
GAP = 4.3e-6       # distance from the lumen to the matrix ring, so the ring starts at 8.3e-6 m
L_MIN = 3.0e-7     # shortest edge the mesh keeps [m]
K_BULK = 2.5e3     # bulk modulus of the lumen [Pa]
INFLATION = 1.5e5  # rate at which the pressure in the ring rises [Pa/s]
DURATION = 2.0e-3  # simulated time [s]
ZETA = 1.0e-3      # damping coefficient [N s/m^2], low so the drag stays far below the load
E = 1.0e4          # Young modulus of the matrix [Pa]
H = 1.0e-6         # thickness of the matrix [m]
NU = 1.0 / 3.0     # Poisson ratio, which sets the Ogden shear modulus E / (2 (1 + nu))
B_MULT = 0.01      # bending kept small, the explicit step is otherwise at its limit at this damping

# name, law, viscosity [Pa s], Ogden exponent, time step [s]
# The Kelvin-Voigt dashpot is explicit, so in the overdamped scheme it is stable only while
# eta h / l0 stays below about a quarter of the damping coefficient. At 1e-3 Pa s the run
# fails at the first step (deck kept in parameters/failed/ecm_kvm_explicit_limit).
RUNS = [
    ("hookean", "hookean", 0.0, 2.0, 1.0e-8),
    ("ogden", "ogden", 0.0, 6.0, 5.0e-9),
    ("maxwell", "maxwell", 5.0, 2.0, 1.0e-8),
    ("kvm", "kvm", 1.0e-4, 2.0, 1.0e-8),
]

TEMPLATE = """<?xml version="1.0"?>
<global_simulation_parameters>
    <output_mesh_folder_path>../simulation_results/ecm_laws/{name}</output_mesh_folder_path>
    <initial_geometry>lumen</initial_geometry>
    <geometry_lumen_radius>{R0:g}</geometry_lumen_radius>
    <geometry_ecm_gap>{gap:g}</geometry_ecm_gap>
    <geometry_with_lumen>1</geometry_with_lumen>
    <geometry_with_ecm>1</geometry_with_ecm>
    <fixed_face_types>1</fixed_face_types>
    <enable_remeshing>1</enable_remeshing>
    <contact_model_index>0</contact_model_index>
    <dynamic_model_index>1</dynamic_model_index>
</global_simulation_parameters>
<numerical_parameters>
    <damping_coefficient>{zeta:g}</damping_coefficient>
    <simulation_duration>{duration:g}</simulation_duration>
    <sampling_period>{sampling:g}</sampling_period>
    <time_step>{dt:g}</time_step>
    <min_edge_length>{lmin:g}</min_edge_length>
    <contact_cutoff_adhesion>5e-7</contact_cutoff_adhesion>
    <contact_cutoff_repulsion>5e-7</contact_cutoff_repulsion>
    <statistics_period>200</statistics_period>
</numerical_parameters>
<cell_types>
    <cell_type>
        <cell_type_name>lumen</cell_type_name>
        <cell_mass_density>1.0e3</cell_mass_density>
        <cell_bulk_modulus>{kbulk:g}</cell_bulk_modulus>
        <max_inner_pressure>inf</max_inner_pressure>
        <avg_growth_rate>0</avg_growth_rate>
        <target_isoperimetric_ratio>0</target_isoperimetric_ratio>
        <area_elasticity_modulus>0</area_elasticity_modulus>
        <min_vol>1e-14</min_vol>
        <bending_max_angle>180</bending_max_angle>
        <face_types>
            <face_type>
                <global_face_id>4</global_face_id>
                <face_type_name>lumen_face</face_type_name>
                <adherence_strength>0</adherence_strength>
                <repulsion_strength>5e9</repulsion_strength>
                <surface_tension>2e-4</surface_tension>
                <bending_modulus>0</bending_modulus>
            </face_type>
        </face_types>
    </cell_type>
</cell_types>
<ecm>
    <law>{law}</law>
    <young_modulus>{E:g}</young_modulus>
    <membrane_thickness>{h:g}</membrane_thickness>
    <poisson_ratio>{nu:.6f}</poisson_ratio>
    <membrane_viscosity>{eta:g}</membrane_viscosity>
    <ogden_shear_modulus>0</ogden_shear_modulus>
    <ogden_alpha>{alpha:g}</ogden_alpha>
    <prestretch>1</prestretch>
    <bending_rest_flat>0</bending_rest_flat>
    <remodelling_time>0</remodelling_time>
    <growth_viscosity>0</growth_viscosity>
    <inflation_rate>{inflation:g}</inflation_rate>
    <areal_density>2e-4</areal_density>
    <bending_multiplier>{bmult:g}</bending_multiplier>
    <surface_tension>0</surface_tension>
    <adherence_strength>0</adherence_strength>
    <repulsion_strength>5e9</repulsion_strength>
</ecm>
"""


def deck(name, law, eta, alpha, dt):
    return TEMPLATE.format(name=name, R0=R0, gap=GAP, zeta=ZETA, duration=DURATION,
                           sampling=DURATION / 40.0, dt=dt, lmin=L_MIN, kbulk=K_BULK, law=law,
                           E=E, h=H, nu=NU, eta=eta, alpha=alpha, inflation=INFLATION, bmult=B_MULT)


# Stress relaxation of the Maxwell law at a held stretch. The ring is built stretched by
# PRESTRETCH and carries no load; a damping high enough to freeze it over the run holds the
# stretch, so the spring energy must fall as exp(-2 t / tau) with tau = eta / E. Two time
# steps, because the update of the rest length is exact and should not depend on the step.
PRESTRETCH = 1.2
ZETA_HOLD = 100.0
RELAX = [("maxwell_relax_dt1e-7", 1.0e-7), ("maxwell_relax_dt1e-6", 1.0e-6)]


def relax_deck(name, dt):
    text = TEMPLATE.format(name=name, R0=R0, gap=GAP, zeta=ZETA_HOLD, duration=DURATION,
                           sampling=DURATION / 40.0, dt=dt, lmin=L_MIN, kbulk=K_BULK, law="maxwell",
                           E=E, h=H, nu=NU, eta=5.0, alpha=2.0, inflation=0.0, bmult=B_MULT)
    text = text.replace("<prestretch>1</prestretch>", "<prestretch>%g</prestretch>" % PRESTRETCH)
    return text.replace("<statistics_period>200</statistics_period>", "<statistics_period>%d</statistics_period>" % max(1, round(2.0e-6 / dt)))


parser = argparse.ArgumentParser()
parser.add_argument("--run", action="store_true", help="run the decks after writing them")
parser.add_argument("--build", default=os.path.join(root, "build"), help="directory holding the binary")
args = parser.parse_args()

folder = os.path.join(root, "parameters", "ecm_laws")
os.makedirs(folder, exist_ok=True)
for name, law, eta, alpha, dt in RUNS:
    with open(os.path.join(folder, name + ".xml"), "w") as f:
        f.write(deck(name, law, eta, alpha, dt))
    print("%-10s law %-8s eta %8.1e Pa s  alpha %g  dt %.0e s  steps %d" % (name, law, eta, alpha, dt, round(DURATION / dt)))
for name, dt in RELAX:
    with open(os.path.join(folder, name + ".xml"), "w") as f:
        f.write(relax_deck(name, dt))
    print("%-22s maxwell held at stretch %g, dt %.0e s, steps %d" % (name, PRESTRETCH, dt, round(DURATION / dt)))
    RUNS.append((name, "maxwell", 5.0, 2.0, dt))
print("decks in parameters/ecm_laws/")

if not args.run:
    sys.exit(0)

binary = os.path.join(args.build, "simucell2d")
if not os.path.exists(binary):
    sys.exit("no binary at %s, build it first" % binary)
for name, law, eta, alpha, dt in RUNS:
    print("\n=== %s ===" % name, flush=True)
    start = time.time()
    proc = subprocess.run([binary, os.path.join(folder, name + ".xml")], cwd=args.build)
    print("wall %.1f s, exit code %d" % (time.time() - start, proc.returncode), flush=True)
