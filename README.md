# simucell2d

A small C++ program that computes the shape of cells, a fluid lumen and an extracellular
matrix (ECM) in a plane section through a tissue. Each body is a closed outline. The
program moves the outlines until tension, pressure, bending, adhesion and matrix
elasticity are in balance.

It uses the same laws and parameter names as SimuCell3D, so a force balance can be tested
here in seconds before a three dimensional run that takes hours.

| | |
|---|---|
| ![cyst](doc/cyst12_relaxation.png) | **Cyst.** Twelve cells around a lumen relax to force balance. |
| ![division](doc/division.png) | **Division.** A cell is cut across its long axis when it reaches its division area. |
| ![depletion](doc/depletion_sweep_v4_shapes.png) | **Lumen depletion.** A lumen that loses area at fixed perimeter folds into two lobes. |

The energy of each body and every symbol are in [doc/model.md](doc/model.md).

## Install

You need a C++17 compiler and CMake 3.16 or newer. Python 3 is only needed for the
scripts, and ParaView only to look at the results.

**macOS**

```
xcode-select --install
brew install cmake
```

**Linux** (Debian or Ubuntu)

```
sudo apt install build-essential cmake
```

**Windows**

Use WSL (Windows Subsystem for Linux), then follow the Linux lines inside it:

```
wsl --install
```

A native build with Visual Studio has not been tested.

## Build

The same on all three systems:

```
git clone https://github.com/therabinbajagain/simucell2d.git
cd simucell2d
mkdir -p build && cd build
cmake ..
make
ctest
```

`ctest` runs five checks of the forces against their energies. All should pass.

## Run

From the `build` folder, give the program one parameter file:

```
./simucell2d ../parameters/cyst12.xml
```

Or from the repository root, which also prints the wall time:

```
python3 scripts/run.py parameters/cyst12.xml
```

| Parameter file | What it shows |
|---|---|
| `cyst12.xml` | twelve cells around a lumen |
| `cyst12_ecm.xml` | the same cyst inside a matrix shell |
| `cyst12_ecm_nogap.xml` | matrix touching the cells, stress free at the start |
| `pair_division.xml` | two cells growing and dividing |
| `pair_fusion.xml` | two cells joining into one |
| `slit_test.xml` | two facing sheets of cells around a flat lumen |
| `deflate_selfcontact.xml` | a lumen folding onto itself |

To change a run, copy a parameter file and edit the values. The names are those of the
SimuCell3D parameter files.

## Look at the result

Results go to `simulation_results/<name>/`.

| File | Content |
|---|---|
| `outlines.vtk.series` | open this in ParaView to play the whole run |
| `result_<n>.vtk` | one snapshot: outlines with side label, body number, stretch and force |
| `simulation_statistics.csv` | one line per sample for the whole system: areas, pressure, energies |
| `body_statistics.csv` | one line per body per sample |

For a quick picture without ParaView:

```
python3 scripts/plot_outlines.py simulation_results/cyst12/result_0.vtk --out cyst.png
```

## Units

The model is a section of unit depth, so every force is a force per metre of depth and
every energy an energy per metre of depth. Lengths are in metres, pressures in pascal,
tensions in newton per metre.

## Limits

- A plane section has one curvature, not two. It gives trends and balances, not three
  dimensional numbers.
- The damping coefficient does not carry over from a SimuCell3D parameter file.
- Contact model 3 (adhesion energy) has been tested on a pair of cells only.
