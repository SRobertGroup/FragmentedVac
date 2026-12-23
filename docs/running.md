# Running the models

## Environments

Two conda environments are used. On Windows they live in WSL (Ubuntu); on Linux or macOS, activate them directly.

| Environment | File | Provides | Used by |
|---|---|---|---|
| `fracvac_env` | [`conda/fracvac_env.yaml`](../conda/fracvac_env.yaml) | FEniCS 2019.1, bvpy 1.3.1, gmsh 4.11 | every FEM script; mesh generation |
| `mecha` | [`conda/mecha_env.yaml`](../conda/mecha_env.yaml) | openalea.mecha with `SoluteTransport`, gmsh, matplotlib | apoplast and transport models, TZ-cell figures |

```bash
mamba env create -f conda/fracvac_env.yaml
mamba env create -f conda/mecha_env.yaml
mamba activate mecha && pip install -e /path/to/MECHA-dev     # MECHA source checkout
```

- **MECHA cross-section.** `apoplast_nacl.py` and the `cross_section` figure read `tutorials/inputs/Arabidopsis.xml` from the MECHA checkout. By default they look for it at `../../HydroNeedle/MECHA-dev` relative to this repository; to use another location, set `MECHA_DIR=/path/to/MECHA-dev`.
- **Wrappers.** [`src/wsl/run_fenics.sh`](../src/wsl/run_fenics.sh) and [`src/wsl/run_mecha.sh`](../src/wsl/run_mecha.sh) put the right environment on the path and run a script from the repository root. They assume miniforge in `~/miniforge3`. From Windows Git Bash:

  ```bash
  MSYS_NO_PATHCONV=1 wsl bash src/wsl/run_fenics.sh src/tz_cell/growth_fem.py calibrate
  ```

  Inside WSL or on Linux, drop the `MSYS_NO_PATHCONV=1 wsl` prefix.
- **Threads.** When several FEM jobs run at once, cap their threads (`OMP_NUM_THREADS=2 OPENBLAS_NUM_THREADS=2`). Without the cap they slow each other down about 20-fold.

## Generated files

Outputs written by the scripts are not tracked by git, so a fresh clone starts with none: run the steps below to produce them. Only figures finished or assembled by hand, and the archived `pre_bcfix/` outputs, are tracked (see `.gitignore`).

## TZ-cell model (`src/tz_cell/`)

Run the steps in this order; each one reads the outputs of the steps before it. All outputs go to `data/out/tz_cell/` unless noted.

| # | Command | Env | Reads | Writes |
|---|---|---|---|---|
| 1 | `tz_geometry.py` (`fine` for the refined set) | fenics | — | `data/in/tz_cell/*.msh`, `geometry_summary.csv` |
| 2 | `apoplast_nacl.py [t_end_s]` (default 3600 s) | mecha | MECHA `Arabidopsis.xml` | `apoplast_nacl.csv`, `apoplast_nacl_tau.csv` |
| 3 | `growth_fem.py calibrate` | fenics | meshes | `calibration.json`, `growth_calibration.csv` |
| 4 | `cell_osmo.py checks main sweep rer load sos1loc` | mecha | 1–3 | `cell_osmo_*.csv`, `cell_osmo_params.json` |
| 5 | `growth_fem.py constant fused tubulated_11 tubulated_12` | fenics | 3 | `growth_fem_constant_*.csv`, `growth_fields_*_constant.npz` |
| 6 | `growth_fem.py pt fused tubulated_11 tubulated_12` | fenics | 3, 4 | `growth_fem_pt_*.csv`, `growth_fields_*_{control,salt}.npz` |
| 7 | `make_figures.py [names]` | mecha | 1–6 | `figures/fig_tz_*.{svg,png}`, `data/out/figures/fig_4{k,l}_tz.{svg,png}` |
| 8 | `fem_to_vtk.py` | either | 5–6 | `vtk/<run>.pvd` + one `.vtu` per saved time |

Every script lives in `src/tz_cell/`, so step 3, for example, is `bash src/wsl/run_fenics.sh src/tz_cell/growth_fem.py calibrate`.

**Notes on individual steps.**
- **Step 4.** `cell_osmo.py` runs the parts in the order given; with no argument it runs `main`.
- **Steps 5–6.** `growth_fem.py` takes mesh names after the part. `pt_control` and `pt_salt` run one series only.
- **Figure names** for `make_figures.py`: `meshes`, `hydraulics`, `fem`, `sweep`, `cross_section`, `4k_tz`, `4l_tz`. With no name, `meshes`, `hydraulics`, `sweep` and `fem` are drawn. `fem` is Supplemental Fig. S10; `4k_tz` and `4l_tz` are standalone panels no longer used in the manuscript.
- **Hand-edited figures.** Supplemental Figs S9–S11 are assembled by hand from the generated panels, as `figures/SuppS{9,10,11}.svg`. Rerunning the script does not overwrite them.

**Walkthrough notebook.** [src/notebook/tz_cell_coupling.ipynb](../src/notebook/tz_cell_coupling.ipynb) explains how the models hand quantities to each other. It needs the outputs of steps 1–6. Run it in `fracvac_env`, started inside WSL (`conda activate fracvac_env && jupyter lab`). It runs the calibration and short growth runs live, about 15 minutes in all; set `RUN_FEM = False` in its first code cell to use the stored results instead.

**Viewing the FEM in ParaView.**
1. Open `data/out/tz_cell/vtk/<run>.pvd`.
2. Apply *Warp By Vector* with `u` at scale 1.
3. Colour by `growth_yy`: the wall growth stretch, blank in the cytoplasm.

`flow_yy` is the cytoplasm's accumulated flow; it is not growth (see [tz_cell_model.md](tz_cell_model.md#4-growth-fem--growth_formspy-growth_fempy)). The `vtk/` folder takes about 76 MB.

**Test.** `bash src/wsl/run_fenics.sh src/tz_cell/test_growth_forms.py` checks the following:
- the growth weak form against the round-2 static solution;
- follower against dead loads;
- that one Maxwell step removes the cytoplasm's elastic strain;
- the exact wall growth increment.

## Static single-cell model (`src/static/`)

These are the published 6 µm cell and the analyses of revision rounds 1–2 (see [static_model.md](static_model.md)). Run them with `run_fenics.sh`, except `hydraulic_toy.py`, which uses `run_mecha.sh`, and `partition_analysis.py` and `round2_numbers.py`, which need only numpy and pandas.

```bash
bash src/wsl/run_fenics.sh src/static/test_growth_metrics.py       # area metric + growth values
bash src/wsl/run_fenics.sh src/static/test_pressure_partition.py   # BCs, alpha = 0 forms, mesh
bash src/wsl/run_fenics.sh src/static/pressure_partition.py        # Supplemental Fig. S8 data
python src/static/partition_analysis.py
bash src/wsl/run_fenics.sh src/static/make_figures.py fig_pressure_partition
```

`src/static/make_figures.py` takes function names (for example `fig_pressure_partition`, `fig_4l_corrected`). With none, it draws its default set. `data/out/figures/fig_toy_hydraulics.svg` was finished by hand in Inkscape, so do not redraw it unless you mean to lose those edits.
