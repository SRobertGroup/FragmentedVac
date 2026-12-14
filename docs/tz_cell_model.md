# The growing TZ-cell model

This is the model behind Fig. 4k–l, Supplemental Figs S9–S11 and Supplemental Table S1 of the manuscript. It asks whether the shape of the vacuole changes how a root transition-zone (TZ) cell grows when NaCl arrives. The vacuole is either one fused compartment or a tubulated network, as in *vti11*.

Code: [`src/tz_cell/`](../src/tz_cell/). How to run it: [running.md](running.md). Results, checks and the parameters still to verify: [tz_cell_results.md](tz_cell_results.md).

## Why three coupled models

The cytoplasm is treated as a fluid. A fluid at rest carries only a hydrostatic pressure, so at a given turgor the wall feels the same load whatever the vacuole looks like. Two cells at the same turgor therefore grow identically, by construction. Vacuole shape can only matter if it changes the **turgor history** P(t). That history is set by the water and solute exchanges between the soil, the cell wall space (apoplast), the cytosol and the vacuole.

The model therefore chains three parts:

```
 tz_geometry.py        apoplast_nacl.py (MECHA)
 fused / tubulated     NaCl arrival in the root apoplast, c_A(t)
 meshes + tonoplast             │
 perimeter                      ▼
        │            cell_osmo.py  ── water, osmotic and Na⁺ transport ──►  P(t)
        │               ▲  shares the wall growth law                        │
        │               │  (calibration.json)                                │
        └──────────► growth_fem.py ── wall growth FEM driven by P(t) ◄──────┘
                     (bvpy GBVP)       → cell length, growth fields (Fig. 4k)
```

The coupling is one way. P(t) drives the FEM, and the FEM does not feed volumes back. Both models use the same wall growth law, calibrated on the FEM, and their elongation is compared as a consistency check (Supplemental Fig. S10c).

## 1. Geometry — `tz_geometry.py`

| | Value |
|---|---|
| Cell (outside) | 15 × 30 µm, long axis y = root axis |
| Wall thickness | 0.2 µm |
| Protoplast | rounded rectangle, corner radius 1 µm |
| Vacuole occupancy | 70 % of the protoplast area |

- **Fused.** One rounded rectangle, centred, with a uniform cytoplasm margin (1.54 µm). Tonoplast length 72.6 µm.
- **Tubulated.** A random spanning tree on a 6 × 12 lattice, drawn as tubules with rounded ends and junctions.
  - The tubule width is solved so the occupancy is exactly 70 %.
  - Tonoplast length is about 310 µm, 4.3 times the fused cell's.
  - The seed sets the variant (`tubulated_11` … `tubulated_15`); the variants differ by less than 1 % in perimeter.
  - A 2D network cannot contain loops without cutting off pockets of cytoplasm, so it is a tree.
- **Mesh** (gmsh/OCC).
  - Labels: 1 = wall, 2 = cytoplasm. Vacuoles are holes: a fluid vacuole at the cytoplasm's pressure needs no elements.
  - Refined to 0.08 µm at the tonoplast and the wall, coarser in the bulk.
  - The `fine` argument builds a refined set for mesh convergence.
- **Outputs.** Meshes go to `data/in/tz_cell/`. Tonoplast perimeter, vacuole area and other shape numbers go to `data/out/tz_cell/geometry_summary.csv`; the transport model reads them from there.

## 2. NaCl arrival in the apoplast — `apoplast_nacl.py`

- **Method.** Time-stepped solute transport with openalea.mecha `SoluteTransport` (implicit Euler, θ = 1), on MECHA's Arabidopsis root cross-section (`tutorials/inputs/Arabidopsis.xml`).
- **Settings.** Elongation-zone maturity, no Casparian band, MECHA's default water-flow scenario.
- **Boundary condition.** The soil-contact wall nodes are held at 75 mM from t = 0.
- **Wall diffusivity of Na⁺.** 0.2 × the free-solution value.
- **Membranes.** Membranes and plasmodesmata carry no solute here; uptake into the cell is done by `cell_osmo.py`.
- **Output.** c(t) in the walls of the epidermis, cortex and endodermis. The cortex curve is the boundary condition of the transport model.
- **Result.** NaCl arrives within seconds to minutes. Against hours of osmotic adjustment this is effectively a step.

> [!NOTE]
> The pixel size `im_scale = 0.42` µm/px is the value of MECHA's tutorial for this file. It gives a root about 360 µm across, 2.5–3 times wider than a primary Arabidopsis root. If the true scale is smaller, the arrival times shrink about 6–8-fold. The turgor time course and the conclusions do not depend on this.

## 3. Water, osmotic and Na⁺ transport — `cell_osmo.py`

One cell with three compartments: the apoplast A (imposed), the cytosol C and the vacuole V. The model extends the round-2 three-node model ([`src/function/toy_hydraulics.py`](../src/function/toy_hydraulics.py), unchanged) from a 10-minute water balance to hours, adding solutes and growth. It reuses MECHA's:
- membrane and aquaporin conductivities (`data/in/Hydraulics_toy.xml`);
- wall-plus-membrane series conductance;
- van 't Hoff relation with MECHA's gas constant R.

**Shape.** The protoplast is a cylinder of radius a = 7.3 µm and length L(t). It only elongates, because neighbouring cell files hold its width.

**Water** (Kedem–Katchalsky; flows in µm³ s⁻¹, potentials in MPa):

$$J_m = K_m\big[(P_A - P_C) - \sigma(\pi_A - \pi_C)\big],\qquad J_t = K_t\big[(P_C - P_V) - (\pi_C - \pi_V)\big]$$

$$\frac{dV}{dt} = J_m,\quad V = V_C + V_V = \pi a^2 L,\qquad \frac{dV_V}{dt} = J_t$$

**Wall** (Ortega's augmented Lockhart equation, sharing the FEM growth law):

$$\frac{dP_C}{dt} = \varepsilon_w\left(\frac{J_m}{V} - \phi_v\,(P_C - Y)_+\right)$$

The values ε_w = 12.2 MPa (FEM dP/d ln L), Y = 0.3 MPa and φ_v = RER/(P₀ − Y) all come from `calibration.json`.

**Tonoplast.**
- **Area.** A_t = κ (P₂D / A₂D) V_V, with κ = 1.75: the 2D perimeter-to-area ratio of the mesh, carried to 3D by a shape factor between spheres (1.5) and tubes (2). The tubulated-to-fused area ratio is therefore 4.3.
- **Laplace pressure.** P_V = P_C + c_L γ A_t / V_V.
- **Tension.** γ = γ₀ + K_A (A_t/A_ref − 1)₊. A_ref relaxes to A_t with a 1-minute lag, which stands for membrane supply.

**Na⁺** (mol s⁻¹):

| Flux | Law | Scales with |
|---|---|---|
| Plasma-membrane influx | Goldman–Hodgkin–Katz at V_m = −120 mV | plasma-membrane area |
| SOS1 efflux | V_sos c_C / (K_sos + c_C) | plasma-membrane area |
| NHX sequestration | V_nhx c_C / (K_nhx + c_C) | **tonoplast area** |
| Tonoplast leak | P_tl (c_V − c_C) | tonoplast area |

- **Capacities.** They are set relative to the initial Na⁺ loading rate (10 mM h⁻¹): NHX = 1 × and SOS1 = 0.5 × this rate in the fused cell.
- **The geometric effect.** NHX scales with tonoplast area, so the tubulated vacuole has 4.3 times the sequestration capacity. This is the only place where vacuole shape enters the model.

**Background osmolytes** are imported in proportion to wall growth, which keeps their concentrations constant during steady growth. None are imported when growth stops, so Na⁺ is the only osmotic adjustment (`k_adj = 0`).

**Parts of the script.**
- `checks`: stationarity, mass balance, and the limits in which fused = tubulated.
- `main`: the reference runs, fused and five tubulated variants, control and 75 mM at t = 1 h.
- `sweep`: NHX × SOS1 × tonoplast water permeability.
- `rer`: the growth-rate sensitivity.
- `load`: the Na⁺ loading-rate sensitivity.

## 4. Growth FEM — `growth_forms.py`, `growth_fem.py`

**Solver.** Built on bvpy's growing boundary-value problem (`GBVP`), with FEniCS 2019 and plane stress.

**Kinematics.** Multiplicative growth on a fixed reference mesh, with St Venant–Kirchhoff energy W(F_e) det F_g:

$$F = F_e\,F_g$$

**`GrowingCellForm`** (a subclass of bvpy's `MorphoElasticForm`):
- **Turgor P(t).** P acts as a follower hydrostatic pressure in the cytoplasm, with no hydrostatic difference across the tonoplast (isosmotic protoplast, α = 0). The net load is P on the inner face of the wall. P is a `fe.Constant`, reassigned before every step.
- **Neighbouring cell.** It sits on the top face as a self-equilibrated traction: its protoplast pushes down with P, and its lateral walls pull up with P W/(2t). This removes the bulging of an isolated cell's end wall.

**`CellGrowth`** computes the growth increment G per triangle from the exact P1 deformation gradient, then updates F_g ← (I + G) F_g:
- **Wall (label 1): axial Lockhart growth.** Transverse microfibrils let the wall extend only along the root axis:

  $$G = \phi\,\Delta t\,\big(E_{e,yy} - \varepsilon_y\big)_+\; e_y \otimes e_y$$

- **Cytoplasm (label 2): Maxwell fluid.** G = (1 − e^{−Δt/τ})(U_e − I), with τ ≈ 1 s. At time steps of minutes the factor is 1, so the elastic stretch is removed exactly at every step. The cytoplasm then carries only the pressure, at any total deformation.
  - Consequence: in the cytoplasm F_g is accumulated *flow*, not growth. Its distribution inside a fluid loaded only by pressure is not fixed by the physics, so it carries no biological meaning. This is why the VTK export splits F_g into `growth_yy` (wall) and `flow_yy` (cytoplasm).

**Boundary conditions** (a cell inside a file):
- lateral outer faces: u_x = 0 (neighbouring files);
- bottom face: u_y = 0;
- top face: the neighbour-cell traction above.

**Calibration** (`growth_fem.py calibrate`):
1. E_wall = 450 MPa gives a 4.7 % elastic axial strain at P₀ = 0.5 MPa.
2. ε_y = 2.87 % is the strain at the yield turgor Y = 0.3 MPa.
3. φ = 8.19 h⁻¹ makes the lateral walls grow at RER = 0.15 h⁻¹ at P₀.
4. The whole cell elongates at 0.1405 h⁻¹, because the transverse walls do not grow. This is the RER the transport model uses.
5. The run also extracts ε_w = dP/d ln L for the transport model.

**Time stepping.**
- Steps are 2 min at constant P and 4 min under P(t).
- A step is halved if Newton fails or any element folds (`count_inverted`).

**Runs.**
- `constant`: 3 h at P₀. The fused and tubulated cells must give the same length; this is the sanity check.
- `pt`: 6 h under the control and 75 mM turgor histories from `cell_osmo.py`.

**Outputs.**
- Lengths over time: `growth_fem_*.csv`.
- Field snapshots: `growth_fields_*.npz`, holding the reference mesh plus u, F_g,yy and det F at the saved times.
- `fem_to_vtk.py` turns the snapshots into VTU/PVD files for ParaView.

## Main assumptions and limits

- **Dimension.** The FEM is a 2D section with a tree-shaped tubule network. The transport model is 0D, with a 3D tonoplast area obtained by a shape factor.
- **Coupling.** One way, through the shared growth law. The consistency check is that the hydraulic model and the FEM agree on relative elongation within 1.6 %.
- **Osmotic adjustment** is by Na⁺ only: no K⁺, no compatible solutes, no regulation of SOS1 or NHX, no toxicity. Turgor is not regulated, so it can overshoot P₀ at high loading rates.
- **Shape only.** The *vti11* phenotype may involve trafficking defects beyond vacuole shape; this model represents the shape.
- **Unmeasured parameters.** Transporter capacities and the Na⁺ loading rate are not measured for these cells. The length gain depends on them; the ratio of turgor-recovery times is robust. See the [verify] table in [tz_cell_results.md](tz_cell_results.md#parameters-to-check-verify).
