#!/usr/bin/env python3
"""Slit cyst balance sweep: what holds a flat lumen between two sheets of cells.

Three groups are varied, everything else held:

    Lambda = gamma_lat / gamma_ap          tension ratio, sets the junction angle by
                                           cos(theta) = Lambda, so Lambda -> 0 gives flat
                                           lateral walls and Lambda -> 1 gives round cells
    Pi     = p0 R / gamma_ap               how hard the lumen pushes on its own faces, set
                                           through the lumen's initial pressure p0. An apical
                                           face is a circular arc of radius gamma_ap / p, so
                                           Pi -> 0 is the only way a face is flat
    X      = E h / gamma_ap                how stiffly the matrix confines the cyst

    python3 scripts/slit_balance_sweep.py            write the decks and print the cost
    python3 scripts/slit_balance_sweep.py --run      write them and run them in turn
"""

import argparse
import os
import subprocess
import sys
import time

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

GAMMA_AP = 1.0e-3     # apical line tension [N/m]
GAMMA_BAS = 1.0e-3    # basal line tension [N/m]
R_SLIT = 2.0e-6       # half thickness of the slit lumen [m]
A_SLIT = 1.0e-5       # half length of its straight part [m]
N_CELLS = 12
CELL_HEIGHT = 5.0e-6
K_LUMEN = 2.5e3       # bulk modulus of the lumen [Pa]
K_CELL = 2.5e3        # bulk modulus of a cell [Pa]
H_ECM = 1.0e-7        # matrix thickness [m]
ECM_GAP = 1.0e-7      # the matrix sits this far off the basal faces [m]
ZETA = 1.0e-2         # damping [N s/m^2]
DT = 1.0e-8
DURATION = 1.5e-4
SAMPLING = 3.0e-6
L_MIN = 3.0e-7
K_R = 1.0e10          # contact repulsion [N/m^3]
K_A = 1.0e9           # contact adhesion [N/m^3]

LAMBDA = [0.10, 0.25, 0.50, 0.75, 0.90]
PI = [-0.25, 0.0, 0.25]          # p0 = Pi gamma_ap / R
X = [1.0, 10.0]                  # E = X gamma_ap / h


def deck(lam, pi, x):
    gamma_lat = lam * GAMMA_AP
    p0 = pi * GAMMA_AP / R_SLIT
    young = x * GAMMA_AP / H_ECM
    name = "L%03d_P%+03d_X%02d" % (round(lam * 100), round(pi * 100), round(x))
    text = """<?xml version="1.0"?>
<global_simulation_parameters>
    <output_mesh_folder_path>../simulation_results/slit_balance/{name}</output_mesh_folder_path>
    <initial_geometry>slit</initial_geometry>
    <geometry_n_cells>{ncells}</geometry_n_cells>
    <geometry_lumen_radius>{r:g}</geometry_lumen_radius>
    <geometry_slit_half_length>{a:g}</geometry_slit_half_length>
    <geometry_cell_height>{h:g}</geometry_cell_height>
    <geometry_with_lumen>1</geometry_with_lumen>
    <geometry_with_ecm>1</geometry_with_ecm>
    <geometry_ecm_gap>{gap:g}</geometry_ecm_gap>
    <fixed_face_types>0</fixed_face_types>
    <free_faces_basal>1</free_faces_basal>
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
    <statistics_period>50</statistics_period>
</numerical_parameters>
<cell_types>
    <cell_type>
        <cell_type_name>epithelial</cell_type_name>
        <cell_mass_density>1.0e3</cell_mass_density>
        <cell_bulk_modulus>{kcell:g}</cell_bulk_modulus>
        <max_inner_pressure>inf</max_inner_pressure>
        <avg_growth_rate>0</avg_growth_rate>
        <target_isoperimetric_ratio>0</target_isoperimetric_ratio>
        <area_elasticity_modulus>0</area_elasticity_modulus>
        <min_vol>1e-14</min_vol>
        <bending_max_angle>180</bending_max_angle>
        <face_types>
            <face_type>
                <global_face_id>0</global_face_id>
                <face_type_name>apical</face_type_name>
                <adherence_strength>0</adherence_strength>
                <repulsion_strength>{kr:g}</repulsion_strength>
                <surface_tension>{gap_ap:g}</surface_tension>
                <bending_modulus>0</bending_modulus>
            </face_type>
            <face_type>
                <global_face_id>1</global_face_id>
                <face_type_name>lateral</face_type_name>
                <adherence_strength>{ka:g}</adherence_strength>
                <repulsion_strength>{kr:g}</repulsion_strength>
                <surface_tension>{glat:g}</surface_tension>
                <bending_modulus>0</bending_modulus>
            </face_type>
            <face_type>
                <global_face_id>2</global_face_id>
                <face_type_name>basal</face_type_name>
                <adherence_strength>0</adherence_strength>
                <repulsion_strength>{kr:g}</repulsion_strength>
                <surface_tension>{gbas:g}</surface_tension>
                <bending_modulus>0</bending_modulus>
            </face_type>
        </face_types>
    </cell_type>
    <cell_type>
        <cell_type_name>lumen</cell_type_name>
        <cell_mass_density>1.0e3</cell_mass_density>
        <cell_bulk_modulus>{klumen:g}</cell_bulk_modulus>
        <max_inner_pressure>inf</max_inner_pressure>
        <initial_pressure>{p0:g}</initial_pressure>
        <avg_growth_rate>0</avg_growth_rate>
        <target_isoperimetric_ratio>0</target_isoperimetric_ratio>
        <area_elasticity_modulus>0</area_elasticity_modulus>
        <min_vol>1e-14</min_vol>
        <face_types>
            <face_type>
                <global_face_id>4</global_face_id>
                <face_type_name>lumen_face</face_type_name>
                <adherence_strength>0</adherence_strength>
                <repulsion_strength>5e9</repulsion_strength>
                <surface_tension>0</surface_tension>
                <bending_modulus>0</bending_modulus>
            </face_type>
        </face_types>
    </cell_type>
</cell_types>
<ecm>
    <law>hookean</law>
    <young_modulus>{young:g}</young_modulus>
    <membrane_thickness>{hecm:g}</membrane_thickness>
    <poisson_ratio>0.333333</poisson_ratio>
    <membrane_viscosity>0</membrane_viscosity>
    <prestretch>1</prestretch>
    <bending_rest_flat>0</bending_rest_flat>
    <remodelling_time>0</remodelling_time>
    <growth_viscosity>0</growth_viscosity>
    <areal_density>2e-4</areal_density>
    <bending_multiplier>1</bending_multiplier>
    <surface_tension>0</surface_tension>
    <adherence_strength>0</adherence_strength>
    <repulsion_strength>2e9</repulsion_strength>
</ecm>
""".format(name=name, ncells=N_CELLS, r=R_SLIT, a=A_SLIT, h=CELL_HEIGHT, gap=ECM_GAP,
           zeta=ZETA, duration=DURATION, sampling=SAMPLING, dt=DT, lmin=L_MIN,
           kcell=K_CELL, kr=K_R, ka=K_A, gap_ap=GAMMA_AP, glat=gamma_lat, gbas=GAMMA_BAS,
           klumen=K_LUMEN, p0=p0, young=young, hecm=H_ECM)
    return name, gamma_lat, p0, young, text


parser = argparse.ArgumentParser()
parser.add_argument("--run", action="store_true")
parser.add_argument("--build", default=os.path.join(root, "build"))
args = parser.parse_args()

folder = os.path.join(root, "parameters", "slit_balance")
os.makedirs(folder, exist_ok=True)

rows = []
for lam in LAMBDA:
    for pi in PI:
        for x in X:
            name, glat, p0, young, text = deck(lam, pi, x)
            with open(os.path.join(folder, name + ".xml"), "w") as f:
                f.write(text)
            rows.append((name, lam, pi, x, glat, p0, young))

import math
print("%-18s %7s %7s %5s %11s %9s %11s %8s" %
      ("run", "Lambda", "Pi", "X", "g_lat [N/m]", "p0 [Pa]", "E [Pa]", "theta"))
for name, lam, pi, x, glat, p0, young in rows:
    print("%-18s %7.2f %7.2f %5.0f %11.2e %9.1f %11.2e %7.0f deg"
          % (name, lam, pi, x, glat, p0, young, math.degrees(math.acos(min(1.0, lam)))))
steps = int(DURATION / DT)
print("\n%d runs, %d steps each, about %.0f s in all at the measured rate"
      % (len(rows), steps, len(rows) * steps / 3500.0))

if not args.run:
    sys.exit(0)

binary = os.path.join(args.build, "simucell2d")
if not os.path.exists(binary):
    sys.exit("no binary at %s, build it first" % binary)

for i, (name, lam, pi, x, glat, p0, young) in enumerate(rows, 1):
    print("\n=== %d/%d %s  Lambda %.2f  Pi %+.2f  X %.0f ===" % (i, len(rows), name, lam, pi, x), flush=True)
    start = time.time()
    proc = subprocess.run([binary, os.path.join(folder, name + ".xml")], cwd=args.build)
    print("wall %.1f s, exit code %d" % (time.time() - start, proc.returncode), flush=True)
    if proc.returncode != 0:
        sys.exit("run %s failed" % name)
