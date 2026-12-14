# The static single-cell model (published version and revision rounds 1–2)

This is the original FEM of the preprint. It treats a small square cell with either a fused vacuole or nine vacuole fragments, and inflates it elastically by a pressure applied on the tonoplast. Revision rounds 1 and 2 corrected and extended it. Since round 3 it is a control in the manuscript (Supplemental Fig. S8); the main model is the growing TZ cell ([tz_cell_model.md](tz_cell_model.md)).

Code: [`src/static/`](../src/static/), with the shared library in [`src/function/`](../src/function/). How to run it: [running.md](running.md#static-single-cell-model-srcstatic).

## Geometry and material

- **Cell.** A square with rounded corners: side 6 µm (6.4 µm outside), corner radius 1 µm, wall 0.2 µm.
- **Vacuole.** The area is the same in both configurations: π × 2.8² = 24.63 µm², about 70 % of the protoplast.
  - **Fused** (`data/in/single_cell_hvac.geo`): one disc.
  - **Fragmented** (`data/in/single_cell_fvac.geo`): nine smaller discs with the same total area.
- **Material.** Saint-Venant–Kirchhoff hyperelasticity in plane stress. Young's modulus is 100 MPa in the wall and 1 MPa in the cytoplasm and at the cell interface, with Poisson's ratio 0.3. The pressure is in MPa.
- **Measure.** Growth is the relative change of the cell's deformed area.

## What changed during the revision

| Round | Change | Where |
|---|---|---|
| 1 | **Area measurement.** The ParaView → ImageJ → R alpha-shape chain used a different α per configuration, which inflated the fragmented areas. It is replaced by an exact measurement of the P1 deformed outline. | `function/growth_metrics.py`; [static_verification.md](static_verification.md) |
| 1 | **Pressure continuation** (`solve_ramp`), for geometries Newton cannot reach in one step | `function/run_model.py` |
| 1 | **Geometry study.** Lobe number, arrangement, interconnection; candidate predictors of growth | `study_geometry.py`, `mechanism_analysis.py`, `function/mesh_builder.py` |
| 1 | **Equal force vs equal pressure** | `equal_force_control.py` |
| 2 | **Boundary-condition fix.** The published condition clamped the whole left wall in y, because bvpy compiled the expression without its parentheses. Now one node per lateral wall is pinned. | `function/run_model.py` (`mid_height_nodes`); `test_pressure_partition.py` |
| 2 | **Turgor partition.** A fraction α of turgor sits across the tonoplast, the rest in the cytoplasm; α = 1 is the published model. | `pressure_partition.py`, `function/vforms.py`, `partition_analysis.py` |
| 2 | **Fluid or incompressible cytoplasm** | `fluid_cytoplasm.py` |
| 2 | **Three-node hydraulic model** (apoplast, cytosol, vacuole) with MECHA conductances | `hydraulic_toy.py`, `function/toy_hydraulics.py` |

## Scripts and outputs

| Script | Writes | Used for |
|---|---|---|
| `sweep_pressure.py` | `data/out/csv/results_exact.csv` | round-1 Fig. 4l (corrected) |
| `equal_force_control.py` | `equal_force_control.csv` | round-1 response |
| `study_geometry.py` | `geometry_study.csv`, meshes in `data/in/study/` | round-1 response |
| `mechanism_analysis.py` | `mechanism_predictors.csv` | round-1 response |
| `pressure_partition.py [main jitter occupancy softcyto]` | `pressure_partition*.csv` | **Supplemental Fig. S8** |
| `partition_analysis.py` | `turgor_equivalent.csv` | round-2 response |
| `fluid_cytoplasm.py [curves incompressible fields]` | `fluid_cytoplasm_curves.csv`, `data/out/fields/fig4k_*.npz` | round-2 Fig. 4k–l (replaced in round 3) |
| `hydraulic_toy.py [checks salt sweep]` | `toy_salt_step*.csv`, `toy_conductance_sweep.csv` | round-2 response |
| `round2_numbers.py [csv_dir]` | `round2_numbers.json` | every FEM number quoted in round 2 |
| `make_figures.py [fig_…]` | `data/out/figures/` | figures of rounds 1–2 and S8 |
| `test_growth_metrics.py` | — | area metric and growth values at 0.075 MPa |
| `test_pressure_partition.py` | — | boundary conditions, α = 0 formulations, soft cytoplasm, mesh |

> [!IMPORTANT]
> **Round-1 numbers and the round-2 boundary-condition fix.**
> - **Before the fix:** the round-1 response used the outputs of `sweep_pressure.py`, `equal_force_control.py`, `study_geometry.py` and `mechanism_analysis.py`, for example 5.55 / 6.18 % growth at 0.075 MPa.
> - **After the fix:** rerunning these scripts gives the corrected values, for example 5.84 / 6.44 %, which is what `test_growth_metrics.py` checks.
> - **Where the round-1 CSVs are.** They are no longer tracked, but stay in the git history (up to commit `8fc250d`).
> - **Round-2 outputs** (`pressure_partition*`, `fluid_cytoplasm*`, `turgor_equivalent.csv`) were computed after the fix. Their pre-fix versions are archived, and tracked, in `data/out/csv/pre_bcfix/` and `data/out/fields/pre_bcfix/`.

## Published pipeline (kept for reference)

These files belong to the pipeline of the preprint and are not used by the scripts above:
- `src/notebook/FragmentedVacuol.ipynb`;
- `src/static/analysis.R`, with `src/function/io_function.R`;
- `src/function/extract_surf.py` and `src/function/lib_fun.py`;
- the outputs they write: `data/out/hvac_*.xdmf` (notebook), the `*_surface.csv` files (`extract_surf.py`, in ParaView), and `results.csv` and `rel_growth.svg` (`analysis.R`). These are no longer tracked; the published versions stay in the git history (up to commit `8fc250d`). `data/out/Strain_TP_075.png` is a ParaView screenshot and stays tracked.

`analysis.R` is superseded: it reconstructed the deformed outline with an alpha-shape, using a different α per configuration (α = 5 fragmented, 3 fused).
