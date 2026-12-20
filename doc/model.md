# simucell2d: objective and potential energy

## 1. Objective

simucell2d solves the mechanics of a plane section through a tissue: cells, a fluid
lumen and an extracellular matrix (ECM), each drawn as a closed outline of nodes and
edges. It answers one question: **given the tensions, pressures, adhesion and matrix
stiffness, which shape is in force balance?**

| Aim | Status |
|---|---|
| Test force balances of the cyst and slit lumen cheaply before a SimuCell3D run | in use |
| Use the same laws and deck tag names as SimuCell3D, so parameters carry over | done |
| Contact energy from which the junction angle follows the tension balance | done (contact model 3), tested on a cell pair only |
| Active contraction, excitation, per cell parameters (myocardium) | not built |
| Coupling to expression models (cell state to mechanical parameters) | not built |

Limits: a plane section has one curvature, not two, so it gives trends and balances,
not three dimensional numbers. All energies and forces are per metre of depth.

## 2. State and dynamics

Unknowns are the node positions $\mathbf{x}_i$. The force on a node is
$\mathbf{F}_i = -\partial E/\partial \mathbf{x}_i$ plus the non conservative terms of section 6.

| `dynamic_model_index` | Equation | Meaning |
|---|---|---|
| 0 | $m_i \ddot{\mathbf{x}}_i = \mathbf{F}_i - \zeta \dot{\mathbf{x}}_i$ | with inertia, semi implicit Euler |
| 1 | $\zeta \dot{\mathbf{x}}_i = \mathbf{F}_i$ | overdamped, forward Euler |

$m_i$ node mass, $\zeta$ damping coefficient (`damping_coefficient`). Stability of the
overdamped scheme needs $\Delta t < 2\zeta/k$, with $k$ the stiffest spring.

Total energy:

$$E = \sum_{\text{cells}} E_c + E_{\text{lumen}} + \sum_{\text{ECM}} E_m + E_{\text{contact}}$$

## 3. Cell (epithelial)

$$E_c = \underbrace{K\left[A\ln\frac{A}{A_0} - A\right]}_{\text{area}}
+ \underbrace{\sum_e \gamma_{s(e)}\, l_e}_{\text{line tension}}
+ \underbrace{\frac{K_L}{2}\left(\frac{L}{L_0}-1\right)^2}_{\text{perimeter}}
+ \underbrace{\sum_i \frac{2\kappa_i}{l_{i-1}+l_i}\left(1-\cos\theta_i\right)}_{\text{bending}}
+ \underbrace{\sum_i \frac{k_s}{2}\,\bar l_i\,(\delta_s-d_i)^2}_{\text{self contact}}$$

| Term | Force or stress it gives | Symbols and deck tags |
|---|---|---|
| Area | pressure $p = -K\ln(A/A_0)$, capped at `max_inner_pressure` | $K$ bulk modulus [Pa] `cell_bulk_modulus`; $A$ area; $A_0$ target area, $\dot A_0$ = `avg_growth_rate` |
| Line tension | tension $\gamma_s$ along each edge | $\gamma_s$ [N/m] `surface_tension`, one value per side $s$: apical (faces lumen), lateral (faces a cell), basal (faces ECM); $l_e$ edge length |
| Perimeter | extra tension $\frac{K_L}{L_0}\left(\frac{L}{L_0}-1\right)$ on every edge | $K_L$ [J] `area_elasticity_modulus`; $L$ perimeter; $L_0$ rest perimeter, fixed or $\sqrt{q A}$ with $q$ = `target_isoperimetric_ratio` |
| Bending | resists the turn at each node; small angle limit $\frac{\kappa}{2}\oint C^2 ds$ | $\kappa$ [J] `bending_modulus`; $\theta_i$ turning angle at node $i$; $C$ curvature; skipped above `bending_max_angle` |
| Self contact | pushes a fold off itself when $d_i < \delta_s$ | $k_s$ [N/m³] `self_repulsion_strength`; $\delta_s$ `self_contact_cutoff`; $d_i$ distance of node $i$ to a non neighbouring part of its own outline; $\bar l_i$ length the node stands for |

The side of an edge (apical, lateral, basal) is set from what it touches, unless
`fixed_face_types` is on.

## 4. Lumen

Same form as the cell with one side type:

$$E_{\text{lumen}} = K\left[A\ln\frac{A}{A_0(t)} - A\right] + \gamma L
+ \frac{K_L}{2}\left(\frac{L}{L_0}-1\right)^2
+ \sum_i \frac{2\kappa}{l_{i-1}+l_i}\left(1-\cos\theta_i\right)
+ \sum_i \frac{k_s}{2}\,\bar l_i\,(\delta_s-d_i)^2$$

| Use | Setting |
|---|---|
| Fluid filled lumen | $K$ and $A_0$ set the lumen pressure $p_L = -K\ln(A/A_0)$ |
| Depletion | $A_0(t)$ lowered at a constant rate; with a stiff $K_L$ the perimeter stays fixed, so the reduced area $v = \sqrt{4\pi A}/L$ falls |
| Membrane without tension | $\gamma = 0$, shape then selected by bending alone at given $A$ and $L$ |

The lumen never adheres ($w = 0$ in contact model 3).

## 5. ECM

An ECM body is a line of thickness $h$ (a section through a sheet). It has no area
term and no pressure.

$$E_m = \sum_e \psi(l_e, l_{0,e}) + \sum_e \gamma_m\, l_e
+ \sum_i \frac{2B}{l_{i-1}+l_i}\left[1-\cos\left(\theta_i-\theta_{0,i}\right)\right]$$

Edge energy $\psi$ by law (`law`), with stretch $\lambda = l/l_0$ and edge stiffness
$K_e = E h/l_0$:

| Law | Edge energy $\psi$ | Edge force (tensile positive) |
|---|---|---|
| Hookean | $\frac{1}{2}K_e(l-l_0)^2$ | $K_e(l-l_0)$ |
| Kelvin-Voigt | same spring | $K_e(l-l_0) + \eta_e\, \dot l$, with $\eta_e = \eta h/l_0$ (dissipative) |
| Maxwell | $\frac{1}{2}K_e(l-l_r)^2$ | $K_e(l-l_r)$; inner rest length relaxes, $l_r \to l + (l_r-l)\,e^{-\Delta t/\tau}$, $\tau = \eta_e/K_e$ |
| Ogden (one term, incompressible, plane strain) | $h\, l_0\, \frac{\mu_1}{\alpha}\left(\lambda^{\alpha}+\lambda^{-\alpha}-2\right)$ | $h\,\mu_1\left(\lambda^{\alpha-1}-\lambda^{-\alpha-1}\right)$, $\mu_1 = 2\mu_0/\alpha$ |

| Symbol | Meaning |
|---|---|
| $E$, $\nu$, $\eta$ | Young modulus [Pa], Poisson ratio, viscosity [Pa s] |
| $h$ | sheet thickness [m] |
| $\mu_0$ | small strain shear modulus [Pa], given or $E/(2(1+\nu))$; $\alpha$ Ogden exponent. Small strain tangent $4\mu_0 h$ |
| $\gamma_m$ | optional line tension of the matrix [N/m] |
| $B$ | bending modulus [J], given or `bending_multiplier` $\times\ E h^3/(12(1-\nu^2))$ |
| $\theta_{0,i}$ | rest turn. Captured from the built shape, so the matrix starts stress free; zero if `bending_rest_flat` |
| $l_0$ | rest length, built length divided by `prestretch` |

Rest state evolution (optional, not derived from an energy):

| Process | Rule |
|---|---|
| Remodelling | $l_0 \to l + (l_0 - l)\,e^{-\Delta t/t_r}$, $t_r$ = `remodelling_time` |
| Growth | $\dot l_0/l_0 = (f/h - \sigma_h)/\eta_g$, $f$ edge force, $\sigma_h$ = `growth_homeostatic`, $\eta_g$ = `growth_viscosity`; lengthening only if `growth_only` |

Standing assumption for the cyst without a gap: the matrix is stress free in the
shape it is built in, and neither remodels nor grows afterwards.

## 6. Contact between bodies

| `contact_model_index` | Type | Law |
|---|---|---|
| 0 | spring, node against edge | repulsion force $k_r\, \bar l\, d$ on overlap $d$; adhesion pull $k_a\, \bar l\,(d_c - d)$ at separation $d$ between the hardening distance $d_h$ and the adhesion cutoff $d_c$, and $k_a\, \bar l\, d$ below $d_h$ ($k_a$ [N/m³] = `adherence_strength`; $d_h$ is half the larger of the two contact cutoffs). A force law, not an energy. The junction angle does not follow the tension balance (measured about 130° whatever the tensions) |
| 2 | coupling, edge to edge | facing edges are tied and share force and mass; tension on a coupled side is $\gamma - w_c$, $w_c$ = `coupled_adhesion_energy` |
| 3 | adhesion energy | energy below; exact gradient |

Contact model 3, per sample point with signed gap $g$ (positive outside), well half
width $\delta$ (`adhesion_range`):

$$\varphi(g) = \begin{cases}
-w\left[1-(g/\delta)^2\right]^2 & 0 \le g < \delta\\[2pt]
-w\left[1-(g/\delta)^2\right]^2 + \tfrac{1}{2}k_r g^2 & -\delta < g < 0\\[2pt]
0 & g \ge \delta
\end{cases}
\qquad
E_{\text{contact}} = \sum_{\text{samples}} \frac{l_e}{4}\,\varphi(g)$$

Two samples per edge, each pair of surfaces seen from both sides, so a contact of
length $\ell$ lowers the energy by $w\,\ell$.

| Symbol | Meaning |
|---|---|
| $w$ | adhesion energy per unit contact length [N/m], `adhesion_energy`, mean of the two sides; zero against the lumen |
| $k_r$ | repulsion stiffness [N/m³], `repulsion_strength` |

Consequence: a cell to cell interface carries the effective tension $2\gamma - w$, and
the junction of two equal cells satisfies $\cos\theta = 1 - w/(2\gamma)$.

## 7. Not part of the energy

| Item | Rule |
|---|---|
| Remeshing | an edge longer than $3\,l_{min}$ is split, shorter than $l_{min}$ is collapsed |
| Division | cut through the centroid, perpendicular to the long axis, at a drawn division area |
| Fusion | two bodies closer than `fusion_distance` are joined along their facing arcs |

## 8. Dimensionless groups used in the sweeps

| Group | Definition | Reads as |
|---|---|---|
| $\Lambda$ | $\gamma_{lat}/\gamma_{ap}$ | lateral over apical tension |
| $\Pi$ | $p_0 R/\gamma_{ap}$ | lumen pressure over apical tension |
| $X$ | $E h/\gamma_{ap}$ | matrix stiffness over apical tension |
| $\Gamma$ | $\gamma_{ap}/(K R_{cell})$ | tension over cell bulk stiffness; $\ln(A/A_0) = -\Gamma$ |
| $\Lambda_b$ | $(\kappa/\Delta p)^{1/3}/l_{min}$ | bending length in mesh edges. In the depletion sweep the shape agrees across runs over the whole deflation from 7 on; the run at 5.5 differs early ($v$ of 0.9 and 0.75) and agrees only from $v \le 0.6$; at 4 and below the mesh sets the shape |
| $v$ | $\sqrt{4\pi A}/L$ | reduced area, 1 for a circle |
