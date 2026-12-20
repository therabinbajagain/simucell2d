# Transfer of plane-solver results to SimuCell3D

Record of what the plane solver established, and what each result implies for the
three-dimensional cyst and lumen work. Written for use alongside SimuCell3D, not as a
description of the plane solver itself.

## 1. Provenance and scope of transfer

The plane solver (`simucell2d`) is an independent implementation. It shares no source with
SimuCell3D and therefore tests the model, not the code: a defect in Steve's contact or
remeshing routines cannot appear in it, and a defect it exposes is a property of the energy.
Its deck tags, face types and laws follow SimuCell3D wherever a plane analogue exists.

Transferable: dimensionless groups, the direction of every trend, and the existence or
non-existence of an equilibrium. Not transferable: raw parameter values, because the plane
model is a section of unit depth and every energy is an energy per metre of depth; and any
threshold whose value depends on the second principal curvature.

| Quantity | SimuCell3D | Plane solver |
| --- | --- | --- |
| Surface or line tension | `surface_tension`, N/m, acts on area | N/m, acts on length |
| Bulk modulus | `cell_bulk_modulus`, Pa, acts on volume | Pa, acts on area |
| Bending modulus | `bending_modulus`, J | J, per metre of depth |
| Repulsion, adhesion | `repulsion_strength`, `adherence_strength`, N/m^3 | N/m^3 |
| Damping | `damping_coefficient`, N s/m | N s/m^2 |
| Laplace pressure | 2 gamma / R | gamma / R |

The damping coefficient does not carry over: a node carries a mass per metre of depth, so the
ratio zeta / m, which sets the relaxation time, has to be matched rather than the value of
zeta. The area spring is the same case: the plane analogue acts on the perimeter and required
K_L near 2e-4 J against the 1e-10 J of the three-dimensional area spring.

## 2. The flat lumen

### 2.1 Non-existence of a stress-free flat lumen

The hinge energy in `cell::apply_bending_forces` is E = c (1 - n1 . n2) with
c = 3 kappa l^2 / (A1 + A2). It vanishes when two faces are coplanar, there is no rest-angle
input, and the Juelicher alternative carries `spontaneous_curvature` with default zero. Flat
is therefore the zero of every hinge in the cells and in the lumen cell.

This does not make a flat lumen stress-free, because the lumen is a closed surface. By the
Willmore inequality,

    integral of (2H)^2 dA >= 16 pi,    so    E_bend >= 8 pi kappa

with equality only for the sphere and independently of its radius. The plane counterpart is
the integral of C^2 along a closed curve, bounded below by 4 pi^2 / L. Flattening concentrates
curvature in a rim: for a plane stadium of perimeter L with end radius r, the bending energy
stands to that of the circle of the same perimeter as R / r, and diverges as the ends sharpen.

Consequences. The starting sphere of every lumen run already carries 8 pi kappa, which is a
one-line check against the bending-energy column at t = 0. Reduced volume is necessary for a
flat lumen but buys nothing by itself, since the payer of the rim energy is either the
depletion pressure or the cells.

### 2.2 Flatness of an apical face is a pressure condition

An apical face spanning two junctions carries tension gamma_ap with a pressure jump p_L
across it, so it is an arc of radius

    r_ap = gamma_ap / p_L

A flat face therefore requires Pi = p_L R_L / gamma_ap << 1, not a particular tension ratio.
In the plane, a ring of N cells around a lumen at Pi near zero produces a regular N-gon lumen
with flat faces; the measured lumen pressure in that configuration relaxed to -0.1 Pa and the
faces were flat without any tuning. Anisotropy, not flatness, is what a ring cannot provide: a
slit requires two facing sheets of cells, which is the plane form of the slit disc.

### 2.3 Self-contact threshold

A lumen depleted at fixed perimeter in the plane first touches itself at a reduced measure
v = sqrt(4 pi A) / L of about 0.77, and thereafter interpenetrates unless self-contact is
enabled; the three-dimensional counterpart already observed is v near 0.66. Below those values
a run without self-contact is not a model of anything. The plane implementation is a penalty
between a node and the parts of its own outline that are further than the cutoff away in arc
length, and its force is the exact negative gradient of its energy, including the term from
the length carried by the node, which the three-dimensional version omits.

### 2.4 Scale of a fold

With bending set to zero the width of a fold is the edge length, so the shape is a mesh
artefact. The group that controls this is

    Lambda_b = l_b / l_min,    l_b = (kappa / dp)^(1/3)

With a slowly ramped pressure the first unstable mode is always the lowest, p_c = 3 kappa /
R^3 in the plane, so the mode number is not a free design axis; and at fixed length and area
the equilibrium shape of an inextensible curve does not depend on kappa at all. The only
requirement on kappa is therefore that it resolve the fold, Lambda_b of order five or more.

## 3. The cells

### 3.1 Loss of confluence under the cells' own tension

A cell compressed by its own surface tension settles at

    ln (V / V0) = -2 gamma / (K R)      (three dimensions, from p = 2 gamma / R)
    ln (A / A0) = -gamma / (K R)        (plane)

The plane form was verified across two decades, A / A0 from 0.876 to 0.995 against
exp(-Gamma). At the SimuCell3D values K = 2.5e3 Pa, gamma_ap = 1e-3 N/m and R = 10 um this
predicts an 8 per cent volume loss, and 16 per cent for R = 5 um. A tissue that has lost that
much volume is no longer confluent: its cells separate, each rounds, and the enclosing matrix
is never loaded. In the plane sweep the matrix stretch energy rose a hundredfold, from 3.4e-10
to 3.7e-8 J per metre of depth, purely from removing that shrinkage.

Implication: any cyst campaign that expects cell-cell or cell-matrix mechanics to matter
should first raise the bulk modulus until the volume loss is below about one per cent, which
requires K of order 2 gamma / (0.01 R), near 2e4 Pa at R = 10 um.

### 3.2 Confinement without crowding does nothing

With confluent cells the basal faces still dome between the lateral walls and touch the
enclosing shell near a crown, with a sag of 0.17 to 0.28 of the chord. Raising the matrix
modulus over three decades, E from 1e4 to 1e7 Pa, changed cell shape, cell-cell contact, sag
and lumen thickness by nothing outside scatter. A shell cannot flatten a surface that does not
press on it. The outstanding knob is the packing fraction, the cells' target volume against
the space available, not stiffness.

### 3.3 The junction angle does not follow the tension balance under spring contact

The triple-point balance predicts 2 gamma_ap cos(theta) = sigma_lat, that is
cos(theta) = Lambda with Lambda = gamma_lat / gamma_ap. Measured over 24 junctions per run in
the plane solver with the spring contact model:

| Lambda | predicted | measured | spread |
| --- | --- | --- | --- |
| 0.10 | 84 deg | 133 deg | 9 deg |
| 0.50 | 60 deg | 134 deg | 9 deg |
| 0.90 | 26 deg | 126 deg | 11 deg |

The angle is pinned near 130 degrees over a ninefold change in lateral tension. Under spring
contact the two cells never share an interface: each keeps its own surface and they interact
through a penalty over the contact cutoff, so the corner is set by the cutoff and the spring
stiffness. This is the same class of result as the 90-degree normal filter setting the angle
under the coupling model in SimuCell3D, now shown for the spring model in an independent
program.

Implication, and the most important item in this document: a campaign that sweeps the tension
ratio expecting the junction to respond should first verify that the junction angle responds
at all. In four plane sweeps, every quantity that depends on the junction was inert in Lambda
for this reason.

## 4. Recommended order of work in SimuCell3D

1. Read the bending energy at t = 0 of an existing lumen run and compare with 8 pi kappa.
2. Measure the junction angle against gamma_lat / gamma_ap in an existing cyst run. If it does
   not track arccos(Lambda) under either contact model, no tension sweep in either code is
   informative, and the contact model is the subject of the next piece of work.
3. Raise the cell bulk modulus until the volume loss is under one per cent, then confirm that
   the ECM carries load.
4. Keep the ECM stress-free in its built shape: `prestretch` 1, `bending_rest_flat` 0,
   `remodelling_time` 0, `growth_viscosity` 0. These are already the defaults and they encode
   the assumption that the matrix has remodelled into the shape it starts in and stresses only
   when deformed.
5. Enable self-contact before any run below v = 0.7.
6. Sweep the tension ratio only after step 2 has shown that it can act.

## 5. Numerical notes

- Explicit stability, overdamped integration: dt < 2 zeta / k with k the stiffest spring in
  the system. For a matrix edge the plane form is k = E h / l0; in SimuCell3D the edge
  stiffness carries the lattice factor 4 / sqrt(3) and the divisor 2 (1 + nu). Checking the
  bending and contact stiffnesses alone is not sufficient; the matrix edge springs were three
  decades stiffer than estimated in one case and the run diverged.
- A diverging run exhausts memory in the contact search before any force check sees a
  non-finite value, because the uniform grid is sized from the bounding box. Guarding the grid
  against non-finite positions and against a domain far wider than the cutoff converts an
  out-of-memory kill into a stated instability.
- `bending_max_angle` below 180 degrees drops hinges above the threshold and makes the bending
  force non-conservative; 180 is the only setting for which the energy closes.

## 6. Limits of the transfer

The plane solver cannot settle anything that depends on the second principal curvature: the
disc, the saddle at a junction line, the buckling thresholds of a surface, or the dependence
of shape on reduced volume. It cannot test SimuCell3D's contact, remeshing or division code,
only the model those routines implement. Critical values quoted above in plane form, in
particular the self-contact threshold and the volume-loss fraction, are the plane values; the
three-dimensional forms are given where they differ.
