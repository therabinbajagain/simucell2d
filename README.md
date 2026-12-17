# simucell2d

A plane section solver for epithelial cells, a fluid lumen and an extracellular matrix
line. It is a standalone program, written so that the laws, the parameter names and the
output match the three dimensional code, and so that a ratio chosen there can be tested
here in seconds instead of hours.

## Model

Each body is a closed outline of nodes. Consecutive nodes form an edge, and the outline is
kept counter clockwise so that the normal of an edge points out of the body.

| Term | Form | Deck name |
|---|---|---|
| Inner pressure | p = -K ln(A / A0), pushed along the outward normal of each edge | `cell_bulk_modulus`, `max_inner_pressure` |
| Line tension | one tension per side of a cell, acting along the edge | `surface_tension` |
| Perimeter spring | a spring on the whole outline, towards the target perimeter | `area_elasticity_modulus`, `target_isoperimetric_ratio` |
| Bending | resists the turn between two edges that meet at a node | `bending_modulus`, `bending_max_angle` |
| Contact | a node against the edge of another body, repulsion inside, adhesion outside | `repulsion_strength`, `adherence_strength`, `contact_cutoff_*` |
| ECM line | an edge spring under a Hookean, Kelvin-Voigt, Maxwell or Ogden law | the `<ecm>` block |
| Polarity | contact labels each side apical, lateral or basal every step | `fixed_face_types`, `free_faces_basal` |
| Remeshing | edges longer than three times the minimum are split, shorter ones collapse | `min_edge_length` |

The target area follows `avg_growth_rate`, and the sides are labelled from what each edge
touches: the lumen makes a side apical, another cell lateral, the matrix or a wall basal.

## Units

The model is a section of unit depth, so every energy is an energy per metre of depth and
every force is a force per metre of depth.

| Symbol | Meaning | Unit |
|---|---|---|
| K | bulk modulus of a cell or the lumen | Pa |
| gamma | line tension of one side | N/m |
| kappa | bending modulus | J |
| K_L | perimeter spring constant | J |
| k_r, k_a | repulsion and adhesion strength | N/m^3 |
| zeta | damping coefficient | N s/m^2 |
| rho | mass density | kg/m^3 |
| E, h, nu, eta | matrix modulus, thickness, Poisson ratio, viscosity | Pa, m, -, Pa s |

The damping coefficient does not carry over from the three dimensional deck. A node here
carries a mass per metre of depth, so the ratio zeta / m, which sets the time scale, has to
be matched to the three dimensional one before a run is compared with it.

## Build and run

```
mkdir -p build && cd build
cmake ..
make
./simucell2d ../parameters/cyst12.xml
ctest
```

## Output

The run folder holds one `result_<n>.vtk` per sample, each a set of line segments carrying
the side label, the body number, the body kind and the edge stretch, plus
`outlines.vtk.series`, which ParaView opens as the whole animation. Two tables follow the
run: `simulation_statistics.csv`, one line per sample for the whole system, and
`body_statistics.csv`, one line per body per sample.

## What is not in it yet

- Self contact. An outline can still pass through itself, as in the three dimensional code.
- Cell division and fusion.
- The coupling contact models, so only the spring model is available.
- Growth and remodelling of the matrix rest state.
