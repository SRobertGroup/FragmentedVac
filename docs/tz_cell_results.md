# TZ-cell model: results, checks and parameters to verify

*This is the results log of the growing transition-zone cell model, reported in the manuscript's supplement (Supplemental Figs S9–S11, Supplemental Table S1, Supplemental Text S1). It began as a curiosity-driven follow-up to the round-2 revision. The model itself is described in [tz_cell_model.md](tz_cell_model.md) and how to run it in [running.md](running.md). Code in `src/tz_cell/`, outputs in `data/out/tz_cell/`, figures in `data/out/tz_cell/figures/` and `data/out/figures/fig_4{k,l}_tz.svg`.*

## Question

Does a tubulated (vti11-like) vacuole make a root transition-zone (TZ) cell grow differently from a fused one when three things are realistic:
- the cell size;
- the time scale of growth;
- the exchange of water and solutes, followed through a 75 mM NaCl step?

## Short answer

- **Mechanics alone: no.** With a fluid cytoplasm, the wall only feels the turgor, whatever the vacuole shape. At the same turgor, fused and tubulated cells grow identically over hours (FEM, `fig_tz_fem`b: 47.96 µm for both after 3 h, at most 0.002 µm apart).
- **Water exchange: no.** The cytosol and vacuole re-equilibrate within seconds. Varying the tonoplast water conductance 100-fold changes the result by at most 0.015 percentage points.
- **Na⁺ handling: yes, under conditions.** The tubulated vacuole has 4.3 times more tonoplast, so 4.3 times more NHX capacity. It keeps cytosolic Na⁺ low (2.6 against 18.7 mM). With SOS1 active, less Na⁺ is then pumped back out, so the cell keeps more Na⁺ as osmoticum (42 against 34 mM). Turgor climbs back above the yield threshold 0.9 h sooner (3.3 against 4.2 h after the step). After 6 h the tubulated cell is **3.3 % longer** (hydraulic model) and **3.2 % longer** in the FEM driven by these turgor histories (36.90 against 35.75 µm).
- **When the advantage disappears:**
  - it is zero without SOS1;
  - it shrinks with the share of SOS1 at the plasma membrane, to about 1 % if only a quarter is there. In root meristem cells most SOS1 is on prevacuoles and the tonoplast (Ramakrishna et al. 2025), so the turgor advantage is probably nearer 1 % than 3 %. The lower cytosolic Na⁺ in the tubulated cell does not depend on where SOS1 is;
  - it is small when the NHX capacity is far below or far above the Na⁺ influx;
  - it is at most 3.4 % over the parameter sweep at our TZ growth rate;
  - it rises to 9 % if the cell grew as fast as the whole root (0.73 h⁻¹).
- **A possible cost.** Moving Na⁺ into the vacuole also draws water out of the cytosol. After the step, the tubulated cell's cytosol shrinks to 75 % of its volume, against 87 % in the fused cell.

The geometric (force-transmission) mechanism of the round-1 model does not come back. What the geometry can still do here is ionic: more tonoplast area means more Na⁺ sequestration, which feeds osmotic adjustment. This depends on transporter parameters we have not measured (see [verify] below).

## Set-up

### 1. Geometry (`tz_geometry.py`, Fig. `fig_tz_meshes`)

- **The cell.** 15 × 30 µm outside, which matches the measured TZ: 150–250 µm long with 6–8 cells, so about 29 µm per cell. The wall is 0.2 µm, the protoplast a rounded rectangle, and the vacuole fills 70 % of the protoplast.
- **Fused.** One rounded rectangle with a 1.54 µm cytoplasm margin. Tonoplast 72.6 µm.
- **Tubulated.** A random spanning tree on a 6 × 12 lattice, a random "maze", drawn as tubules with rounded ends.
  - The tubule width (1.89 µm) is set so the occupancy is exactly 70 %. Cytoplasm strands are at least 0.5 µm thick between tubules and 0.25 µm next to the wall.
  - Tonoplast about 310 µm, **4.3 times the fused cell's**. Five random variants differ by less than 1 % in perimeter.
  - A 2D network cannot have loops (they would isolate pockets of cytoplasm), so the network is a tree.
- **Meshes.** About 28 k (fused) and 42 k (tubulated) triangles, refined to 0.08 µm at every interface.
- **Deviation from the plan.** The plan had lobes on a hexagonal grid. They could not reach 70 % occupancy (about 60 % at most) with a non-zero cytoplasm gap, hence the tubule maze.

### 2. Salt arrival in the apoplast (`apoplast_nacl.py`, MECHA)

- **Model.** MECHA `SoluteTransport`, implicit Euler, on MECHA's Arabidopsis cross-section: elongation-zone maturity, no Casparian band, the default water-flow scenario.
- **Boundary condition.** Soil-contact nodes held at 75 mM from t = 0.
- **Wall diffusivity.** Na⁺ at 0.2 × free diffusion, as in ReverseRanathunge2003.
- **Result.** 63 % of the final concentration arrives in 0.5 s at the epidermis walls, 3 s at the cortex and 8 s at the endodermis; 95 % within 30 s. Against hours of osmotic adjustment this is a step. The single-cell model nevertheless uses the cortex curve.

### 3. Single cell: water, osmotic and Na⁺ transport with growth (`cell_osmo.py`)

This extends the round-2 three-node model (`toy_hydraulics.py`, unchanged) from 10 minutes to hours. It still uses MECHA's conductivities, its wall-plus-membrane series formula, van 't Hoff with MECHA's R, and the `HydraulicTonoplast` edge.

- **Water.**
  - Kedem–Katchalsky flows across the plasma membrane and the tonoplast.
  - The protoplast is a cylinder of radius 7.3 µm that only elongates; neighbouring files hold its width.
- **Wall.** The Ortega (augmented Lockhart) equation, dP/dt = ε_w (J_m/V − φ_v (P − Y)₊). It shares its growth law with the FEM:
  - ε_w = 12.2 MPa, Y = 0.3 MPa, φ_v = 0.70 h⁻¹ MPa⁻¹;
  - RER = 0.14 h⁻¹ at P₀ = 0.5 MPa.
- **Tonoplast.**
  - **Area.** A_t = 1.75 × (2D perimeter/area) × V_V, so the 2D perimeter ratio carries over to 3D. The factor 1.75 is between spheres (1.5) and tubes (2).
  - **Laplace pressure** at a resting tension of 0.1 mN/m.
  - **Membrane supply** with a 1-min lag. With the 15-min lag first tried, tension reached 7.4 mN/m, close to lysis; at 1 min it peaks at 0.57 mN/m.
- **Na⁺.**
  - **Influx** follows Goldman–Hodgkin–Katz at −120 mV. At that potential the influx hardly depends on cytosolic Na⁺, so faster sequestration does not by itself pull more Na⁺ in.
  - **SOS1 efflux** and **NHX sequestration**: Michaelis–Menten, with NHX ∝ tonoplast area.
  - A small tonoplast leak.
- **Background osmolytes.** Imported in proportion to growth (constant concentrations in steady growth), and none when growth stops. The only osmotic adjustment is therefore through Na⁺.

### 4. Growth FEM (`growth_forms.py`, `growth_fem.py`, bvpy GBVP)

- **Kinematics.** Multiplicative growth F = F_e F_g on a fixed reference mesh (bvpy `MorphoElasticForm`). St Venant–Kirchhoff, plane stress.
- **Turgor.** P acts as a follower hydrostatic pressure in the cytoplasm, with no difference across the tonoplast (α = 0, isosmotic). P(t) is updated every step.
- **Cytoplasm: a Maxwell fluid.** Each step its elastic stretch is relaxed exactly, F_g ← U_e F_g. It then carries only the pressure, at any total deformation. Its leftover elastic strain is under 1.7 % per step (stress below 2 × 10⁻⁴ MPa).
- **Wall: axial Lockhart growth**, G = φ dt (E_e,yy − ε_y)₊ e_y⊗e_y. The transverse microfibrils restrict growth to the root axis.
  - E_wall = 450 MPa gives a 4.7 % elastic axial strain at 0.5 MPa.
  - ε_y = 2.87 % is the strain at Y = 0.3 MPa.
  - φ = 8.19 h⁻¹ is set so that RER(P₀) = 0.15 h⁻¹ in the lateral walls. The whole cell elongates at 0.1405 h⁻¹, because the transverse walls do not grow.
- **Cell in a file.**
  - The lateral faces are held in x and the bottom in y.
  - On the top face, a self-equilibrated traction stands in for the neighbouring cell: its protoplast pushes down with P, and its lateral walls pull up with P W/2t.
  - This replaces the stiffened top wall of the plan. It removes the bulging artefact of a single isolated cell instead of masking it.
- **Time steps.** 2 min (constant P) or 4 min (P(t)), with 10 s steps during the first 5 min after NaCl, while turgor falls (`REFINE_SALT`). The growth increment is explicit (computed from the state at the start of a step), so a 4-min step spanning the drop kept growing at the pre-salt rate and added 0.9 % of length (runs before 15 Dec 2026). A step is halved if Newton fails or any element folds; there were no folded elements in any run.
- **Why bvpy needed overriding.** bvpy's `HeterogeneousGrowth` (submeshes) and its reference-frame update F_g(I + G) were not used. For a fluid that deforms by 100 %+, relaxation must act in the intermediate configuration, (I + G) F_g, so `CellGrowth` does the update per triangle in numpy from the exact P1 deformation gradient.

### 5. Coupling

The coupling is one way: P(t) from `cell_osmo` drives the FEM. Both models use the same growth law, calibrated on the FEM. The hydraulic model's volume growth and the FEM elongation are compared in `fig_tz_fem`d. Relative elongation agrees to within 1.6 % after 6 h without salt and 0.06 % with salt. The tubulated–fused gap is 3.21 percentage points in the FEM against 3.25 in the hydraulic model.

## Results

### Hydraulics and Na⁺ (Fig. `fig_tz_hydraulics`)

Reference parameters: NHX capacity of the fused cell = the initial Na⁺ influx; SOS1 capacity = half of it; tonoplast water permeability 100 times the plasma membrane's.

| After 75 mM at t = 1 h | Fused | Tubulated (5 variants) |
|---|---|---|
| Turgor minimum | 0.175 MPa | 0.175 MPa |
| Time back above Y (after the step) | 4.19 h | 3.31 h |
| Turgor at 6 h | 0.322 MPa | 0.358 MPa |
| Peak cytosolic Na⁺ | 18.7 mM | 2.6 mM |
| Vacuolar Na⁺ at 6 h | 39.6 mM | 53.6 mM |
| Na⁺ retained by the cell at 6 h | 34.1 mM | 42.4 mM |
| Cytosol volume, minimum (relative to the step) | 0.87 | 0.75 |
| Length at 6 h (control: 68.7 µm for both) | 33.79 µm | 34.89 µm (+3.3 %) |
| Largest tonoplast pressure share α | 0.0003 | 0.0012 |

- **Turgor drop.** The salt step lowers turgor from 0.5 to 0.17 MPa within minutes, identically in both cells. Growth stops below Y.
- **Recovery.** Turgor recovers only as Na⁺ accumulates. The tubulated cell's lower cytosolic Na⁺ means less SOS1 efflux, so more Na⁺ is kept.
- **Tonoplast pressure.** α stays near zero, as in round 2.

### Parameter sweep (Fig. `fig_tz_sweep`a; `cell_osmo_sweep.csv`)

The sweep covers NHX capacity (0–10 × influx) × SOS1 capacity (0–2 × influx) × tonoplast water permeability (1, 10, 100 × the plasma membrane).

- **The tonoplast water permeability is irrelevant**: at most 0.015 percentage points between f_t = 1 and 100.
- **Without SOS1 the gain is 0 %**, even though cytosolic Na⁺ differs strongly (for example 45 against 3 mM at NHX = 1).
- **The largest gain is +3.4 %**, when the fused cell's NHX capacity is about 1–3 × the influx and SOS1 is significant. When SOS1 matches or exceeds the influx, the fused cell does not recover turgor within 6 h, while the tubulated one does.

### Growth rate (Fig. `fig_tz_sweep`b), using the measured numbers

- **Root growth:** 3–4 mm per 24 h, about 146 µm/h.
- **Our TZ cell (RER 0.14 h⁻¹):** gives 28 µm/h over a 200 µm TZ, about 20 % of root growth. The rest would come from the elongation zone.
- **Recovery advantage:** about 0.9 h, set by Na⁺ loading, whatever the growth rate.
- **Length gain:** scales with the growth rate:
  - +1.9 % at 0.07 h⁻¹;
  - +3.3 % at 0.14 h⁻¹;
  - +6.3 % at 0.35 h⁻¹;
  - +9.3 % at 0.73 h⁻¹ (the upper bound, if the TZ produced all root growth).

### SOS1 location (Fig. `fig_tz_sweep`d; `cell_osmo_sos1loc.csv`)

The reference model puts all SOS1 at the plasma membrane, exporting Na⁺. Ramakrishna et al. (2025, Nature 637: 1228) imaged Na⁺ by CryoNanoSIMS in the same cells (epidermal cells where division gives way to elongation) at 25 and 100 mM NaCl for 4 h:
- wild-type cells fill their vacuoles with Na⁺ and keep the cytosol low; *sos1* mutants do the opposite, and at 100 mM lose cytosolic K⁺ and stop growing;
- most SOS1 sits on late endosomes / prevacuoles and the tonoplast; plasma-membrane export dominates only at 2.5 mM NaCl;
- wortmannin traps SOS1 in swollen prevacuoles and on the tonoplast (their Extended Data Fig. 7), which matters for our *vti11* + Wm experiments.

The mechanism is drawn in [img/na_sequestration.svg](img/na_sequestration.svg) (also shown in [tz_cell_model.md](tz_cell_model.md), section 3).

`sos1loc` moves a share 1 − f_pm of the SOS1 capacity to the tonoplast, where it sequesters Na⁺ with the same kinetics and scales with tonoplast area.

| SOS1 at the plasma membrane | Time to regain Y, fused / tubulated (h after NaCl) | Cytosolic Na⁺ at 6 h, fused / tubulated (mM) | Vacuole:cytosol Na⁺, fused / tubulated | Tubulated − fused length |
|---|---|---|---|---|
| 100 % (reference) | 4.19 / 3.31 | 18.6 / 2.3 | 2.1 / 24 | +3.3 % |
| 75 % | 3.79 / 3.20 | 18.0 / 2.0 | 2.4 / 27 | +2.8 % |
| 50 % | 3.48 / 3.12 | 17.4 / 1.8 | 2.8 / 30 | +2.1 % |
| 25 % | 3.21 / 3.05 | 16.7 / 1.7 | 3.1 / 34 | +1.1 % |
| 10 % | 3.08 / 3.01 | 16.2 / 1.6 | 3.3 / 36 | +0.5 % |
| 0 % | 2.99 / 2.99 | 15.9 / 1.6 | 3.5 / 37 | 0.0 % |

- **The turgor advantage needs plasma-membrane export.** It falls in proportion to the share of SOS1 left there. Doubling total SOS1 (1 × influx) gives the same pattern (+3.0 % at 50 %, +1.7 % at 25 %, 0 % at 0 %).
- **Why:** with no export, every Na⁺ ion that enters stays in the cell, whichever compartment it ends up in, and water re-equilibrates within seconds, so turgor is the same in both cells.
- **The low cytosolic Na⁺ is robust:** about ten times lower in the tubulated cell wherever SOS1 sits. It could protect growth through K⁺ and toxicity, which the model does not include.
- **Testable prediction:** the vacuole:cytosol Na⁺ ratio is about ten times higher in tubulated cells. CryoNanoSIMS measures exactly this ratio.

### Na⁺ loading rate (Fig. `fig_tz_sweep`c; `cell_osmo_load.csv`)

The initial Na⁺ influx was varied from 1 to 100 mM h⁻¹, with transporter capacities scaled with it, and with K_m 10/10 mM or 22.8 mM (SOS1, Qiu et al. 2003) / 42 mM (NHX).

| Influx (mM h⁻¹) | Time to regain Y, fused → tubulated (K_m 10) | Ratio, K_m 10 / K_m 22.8–42 | Length gain at 5 h (K_m 10 / 22.8–42) |
|---|---|---|---|
| 1, 3 | turgor does not recover within 6 h | — | ≈ 0 % |
| 10 | 4.19 → 3.31 h | 0.79 / 0.86 | +3.3 % / +2.1 % |
| 30 | 1.40 → 1.11 h | 0.79 / 0.86 | +16 % / +14 % |
| 100 | 0.43 → 0.33 h | 0.78 / 0.88 | +34 % / +37 % |

- The **ratio of recovery times** is the robust result: the tubulated cell regains the yield turgor about 20 % sooner (12–14 % with the measured K_m), whatever the loading rate.
- The **length gain** depends on the loading rate, because loading sets when turgor recovers within the 5 h window. At 30 mM h⁻¹ and above, turgor overshoots P₀ (peak 0.58 MPa tubulated, 0.52 MPa fused at 30 mM h⁻¹), because the model has no turgor regulation, so those gains are overestimates.
- Membrane potential −150 or −180 mV instead of −120 mV: the gain changes by 0.01 percentage points (run before the pixel-size correction).

### Growth FEM (Fig. `fig_tz_fem`)

| Length (µm) | Fused | Tubulated 11 | Tubulated 12 |
|---|---|---|---|
| Start (at P₀, elastically stretched) | 31.30 | 31.30 | 31.30 |
| Constant P₀, 3 h | 47.957 | 47.958 | 47.958 |
| No salt, P(t), 6 h | 73.82 | 73.76 | 73.76 |
| 75 mM at 1 h, P(t), 6 h | 35.75 | 36.90 | 36.90 |
| 75 mM, change since the step | −0.8 % | +2.4 % | +2.4 % |

- **Same turgor, same growth** (`fig_tz_fem`b). Over 3 h at 0.5 MPa the cell grows from 31.3 to 48.0 µm (RER 0.14 h⁻¹) whatever the vacuole shape: at most 0.002 µm apart. A fluid cytoplasm passes the turgor to the wall unchanged, so the tonoplast's shape and length play no role.
- **Without salt** (`fig_tz_fem`c), the turgor histories differ slightly. The tubulated cell is 0.08 % shorter after 6 h, an effect of surface-to-volume in the hydraulic model, not of mechanics.
- **With salt** (`fig_tz_fem`d):
  - Both cells shrink elastically by 2.6 % within minutes. Turgor falls to 0.17 MPa, below the yield threshold, and growth stops within about 20 s.
  - As turgor rises, they lengthen only elastically.
  - Growth restarts at 4.4 h of simulation (3.4 h after NaCl) in the tubulated cell and 5.3 h (4.3 h after NaCl) in the fused cell, matching the transport model's recovery above Y (3.3 and 4.2 h after NaCl) to within one 4-min step. After 6 h the tubulated cell is 3.2 % longer.
- **The models agree.** The FEM and the hydraulic model give the same tubulated–fused gap (3.23 against 3.27 percentage points) and the same shrinkage at the step (−2.61 against −2.63 %). Their relative elongation after 6 h with salt differs by 0.06 %. Before the 10-s steps around NaCl were added, the FEM shrank only 1.7 %: the 4-min step spanning the turgor drop still grew the walls at the pre-salt rate, and every FEM length change after NaCl was 0.9 percentage points too high (the gap was unaffected).
- **Mesh health.** No folded elements in any of the 9 runs. The leftover elastic strain in the cytoplasm stays below 1.7 % after the first relaxation step (Maxwell relaxation at every step).
- **Wall growth field.** Uniform along each lateral wall; the transverse walls do not grow, by construction (axial growth only). It is therefore not shown.

## Checks

All passed except where noted.

- **Growth weak form** (`test_growth_forms.py`):
  - With dead loads, F_g = I and no neighbour traction, it reproduces the round-2 α = 0 solution on the original 6.4 µm cell to 6 × 10⁻¹⁰.
  - Follower and dead load differ by 1.2 % (O(strain)).
  - A Maxwell step leaves |C_e − I| = 2 × 10⁻¹⁵.
  - The wall increment equals φ dt (E_yy − ε_y)₊ exactly, with no transverse growth.
- **Calibration.** The lateral walls grow at exactly 0.15 h⁻¹. No folded elements in any run.
- **Hydraulic model** (`cell_osmo_checks.csv`):
  - The initial state is stationary (dP/dt about 2 × 10⁻¹³).
  - Without salt, turgor drifts by under 0.1 kPa over 3 h. The cause is that the surface-to-volume ratio falls as the cell lengthens.
  - Elongation rate = φ_v (P₀ − Y) to 0.04 %.
  - Water and Na⁺ balances close to 10⁻¹⁵.
  - With NHX = SOS1 = 0 and a non-limiting tonoplast, fused and tubulated turgor differ by under 0.07 kPa.
- **MECHA apoplast:** c → 75 mM everywhere; all concentrations finite.
- **Static-model tests** (`src/static/`), both passing:
  - `test_growth_metrics.py` now expects the values computed after the round-2 boundary-condition fix (5.84 / 6.44 % at 0.075 MPa; previously 5.55 / 6.18 %).
  - `test_pressure_partition.py` covers boundary conditions, the α = 0 formulations, the soft cytoplasm and mesh refinement.

## Parameters to check [verify]

| Parameter | Value | Note |
|---|---|---|
| Wall modulus E_wall | 450 MPa | gives 4.7 % elastic strain at 0.5 MPa in a 0.2 µm wall |
| Turgor P₀, yield Y | 0.5, 0.3 MPa | typical root values |
| Relative elongation rate at P₀ | 0.14 h⁻¹ | TZ; 0.07–0.73 swept |
| Plasma membrane potential | −120 mV | measured −129 to −200 mV (Maathuis and Sanders 1993; Shabala and Lew 2002); −150 and −180 tested, no effect |
| Initial net Na⁺ loading | 10 mM h⁻¹ | sets the recovery time scale; between unidirectional influx and net accumulation (Essah et al. 2003); 1–100 tested |
| SOS1, NHX capacities | 0.5 and 1 × influx; K_m 10 mM | swept 0–2 and 0–10 × |
| SOS1 location | all at the plasma membrane | mostly prevacuoles / tonoplast in meristem cells (Ramakrishna et al. 2025); swept 100–0 % |
| NaCl reflection coefficient σ | 1 | |
| 3D/2D tonoplast factor κ | 1.75 | same for both geometries, so the area ratio is 4.3 |
| Tonoplast water permeability | 100 × plasma membrane | irrelevant from 1 to 100 × |
| Na⁺ wall diffusivity | 0.2 × free (0.23 cm² d⁻¹) | apoplast arrival in seconds either way |

## Limitations

- **Dimension.** The FEM is a 2D section with a tree-shaped tubule network. The hydraulic model is 0D, with a 3D area obtained by a shape factor.
- **Coupling.** One way only: the turgor history drives the FEM, and the FEM does not feed volumes back. Consistency is checked through the shared growth law (`fig_tz_fem`d).
- **Osmotic adjustment** is by Na⁺ only: no K⁺, no compatible solutes (`k_adj` = 0), no regulation of SOS1 or NHX, no toxicity.
- **The neighbouring cell** sits only on the top face. The bottom face is held as a symmetry plane.
- **The vti11 phenotype** may involve trafficking defects beyond vacuole shape; this model gives the shape only.

## Files and how to rerun

| Step | Script | Environment | Outputs in `data/out/tz_cell/` |
|---|---|---|---|
| Meshes | `src/tz_cell/tz_geometry.py` | FEniCS (`src/wsl/run_fenics.sh`) | `geometry_summary.csv`; meshes in `data/in/tz_cell/` |
| Apoplast NaCl | `src/tz_cell/apoplast_nacl.py` | MECHA (`src/wsl/run_mecha.sh`) | `apoplast_nacl.csv`, `apoplast_nacl_tau.csv` |
| Calibration | `src/tz_cell/growth_fem.py calibrate` | FEniCS | `calibration.json`, `growth_calibration.csv` |
| Constant-turgor FEM | `growth_fem.py constant fused tubulated_11 tubulated_12` | FEniCS | `growth_fem_constant_*.csv` |
| Hydraulic model | `src/tz_cell/cell_osmo.py checks main sweep rer load` | MECHA | `cell_osmo_*.csv` |
| FEM under P(t) | `growth_fem.py pt fused tubulated_11 tubulated_12` | FEniCS | `growth_fem_pt_*.csv`, `growth_fields_*.npz` |
| Figures | `src/tz_cell/make_figures.py` | MECHA | `figures/fig_tz_{meshes,hydraulics,sweep,fem}.{svg,png}`; `data/out/figures/fig_4k_tz`, `fig_4l_tz` |
| Tests | `src/tz_cell/test_growth_forms.py` | FEniCS | — |

Cap threads when running several FEM jobs at once (`env OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2`); without the cap they slow each other down about 20-fold.
