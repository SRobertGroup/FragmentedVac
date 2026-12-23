[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25571587.svg)](https://doi.org/10.5281/zenodo.25571587)

# Vacuole shape and root cell growth under salt: models

Oliver Betz<sup>1</sup>, Kurtis Shipman<sup>1</sup>, Adrien Heymans<sup>2,5</sup>, Wylie Tiernan<sup>1</sup>, Graciela Veronica Castro<sup>1</sup>, Roya Campos<sup>1</sup>, Olivia Hazelwood<sup>3</sup>, Coral Martinez<sup>4</sup>, Yuchen Shi<sup>4</sup>, Marisa S. Otegui<sup>4</sup>, Arif Ashraf<sup>3</sup>, Stéphanie Robert<sup>2</sup>, Cecilia Rodriguez-Furlan<sup>1*</sup>

<sub>1. School of Biological Sciences, Washington State University, Pullman, WA 99164, USA</sub>

<sub>2. Umeå Plant Science Center, Department of Forest Genetics and Plant Physiology, Swedish University of Agricultural Science (SLU), 90187 Umeå, Sweden</sub>

<sub>3. Department of Botany, University of British Columbia, Vancouver, BC V6T 1Z4, Canada</sub>

<sub>4. Center for Quantitative Cell Imaging and Department of Biology, University of Wisconsin-Madison, Madison, WI 53706, USA</sub>

<sub>5. Earth and Life Institute, UCLouvain, Louvain-la-Neuve, Belgium</sub>

## About

This repository holds the models of Betz et al. on how the shape of the vacuole, fused or tubulated/fragmented as in *vti11*, affects the growth of root cells exposed to NaCl.

There are two models. Both are reported in the supplement of the manuscript.

| | **TZ-cell model** (current, `src/tz_cell/`) | **Static model** (control, `src/static/`) |
|---|---|---|
| Question | Does vacuole shape change how a root transition-zone cell grows over hours after 75 mM NaCl? | How does a cell inflate elastically when a fused or fragmented vacuole is pressurised? |
| Cell | 15 × 30 µm, fluid cytoplasm, fused vs tubulated vacuole | 6 µm square, elastic cytoplasm, fused vs nine fragments |
| Method | Wall growth FEM (bvpy GBVP) driven by a turgor history from a water–Na⁺ transport model, with NaCl arrival from MECHA | Hyperelastic FEM (bvpy), turgor shared between tonoplast and cytoplasm |
| Manuscript | Supplemental Figs S9–S11, Table S1, Text S1 | Supplemental Fig. S8 (control), Text S1 |

**Main result of the TZ-cell model.**
- **Mechanics alone.** A fluid cytoplasm passes turgor to the wall whatever the vacuole shape, so mechanics alone gives no difference.
- **Na⁺ sequestration.** The tubulated vacuole has 4.3 times more tonoplast, so more NHX capacity. It keeps cytosolic Na⁺ about ten times lower.
- **Turgor recovery.** If SOS1 exports Na⁺ at the plasma membrane, the tubulated cell also retains more Na⁺ as osmoticum. Its turgor recovers above the yield threshold about 20 % sooner, and it is about 3 % longer 5 h after the salt step.
- **Caveats.** This gain falls to about 1 % with a quarter of SOS1 at the plasma membrane, and to zero with none. It also depends on the Na⁺ loading rate. Neither has been measured in these cells.

The details are in [docs/tz_cell_results.md](docs/tz_cell_results.md).

## Documentation

| Document | Contents |
|---|---|
| [docs/tz_cell_model.md](docs/tz_cell_model.md) | The TZ-cell model: geometry, apoplast NaCl, transport equations, growth FEM, calibration, assumptions |
| [src/notebook/tz_cell_coupling.ipynb](src/notebook/tz_cell_coupling.ipynb) | Notebook walking through how the TZ-cell models are coupled, with the growth FEM run live in bvpy |
| [docs/sequestration.md](docs/sequestration.md) | Every Na⁺ flux in the TZ-cell model: equations, units, what each depends on, typical values |
| [docs/tz_cell_results.md](docs/tz_cell_results.md) | Results, numerical checks, and the parameters still to verify |
| [docs/running.md](docs/running.md) | Environments, the order to run the scripts in, outputs, ParaView export, tests |
| [docs/static_model.md](docs/static_model.md) | The static model and what changed in revision rounds 1–2 |
| [docs/static_verification.md](docs/static_verification.md) | Round-1 note on the corrected area measurement |

## Repository layout

```
conda/              environment files: fracvac_env (FEniCS + bvpy), mecha (openalea.mecha)
docs/               documentation (above) and its diagrams (img/)
src/
  tz_cell/          TZ-cell model: tz_geometry, apoplast_nacl, cell_osmo,
                    growth_forms, growth_fem, make_figures, plot_mesh,
                    fem_to_vtk, tests
  static/           static model: pressure sweeps, geometry study, turgor
                    partition, fluid cytoplasm, hydraulic toy, figures, tests
  function/         shared library: meshing, boundary conditions and solve,
                    growth metrics, weak forms, three-node hydraulics
  wsl/              run_fenics.sh / run_mecha.sh: run a script in its environment
  notebook/         FragmentedVacuol.ipynb: the published pipeline;
                    tz_cell_coupling.ipynb: how the TZ-cell models are coupled
data/
  in/               inputs: .geo/.msh of the static cell, MECHA hydraulic parameters
                    (tz_cell/ and study/ meshes are generated)
  out/csv/          static-model results                       (generated)
  out/tz_cell/      TZ-cell results, figures and VTK export    (generated)
  out/figures/      static-model figures (S8, ...) and standalone panels (fig_4k_tz, fig_4l_tz)
```

> [!NOTE]
> Files that a script writes are not tracked by git (see `.gitignore`): a fresh clone has no
> model outputs until the scripts are run. The exceptions are figures finished or assembled
> by hand (`SuppS8–S11.svg`, `fig_4k.svg`, `fig_4l.svg`, `fig_geometry_dose.svg`,
> `fig_toy_hydraulics.svg`, `Strain_TP_075.png`) and the archived pre-fix outputs in
> `pre_bcfix/` folders, which the current code no longer reproduces.

## Install

```bash
git clone https://github.com/SRobertGroup/FragmentedVac.git
cd FragmentedVac
mamba env create -f conda/fracvac_env.yaml     # FEniCS 2019.1, bvpy 1.3.1, gmsh 4.11
mamba env create -f conda/mecha_env.yaml       # then: pip install -e <MECHA checkout>
```

- **MECHA.** The transport parts need an openalea.mecha checkout that includes `SoluteTransport`. Set `MECHA_DIR` to that checkout if it is not at `../../HydroNeedle/MECHA-dev` relative to this repository.
- **Windows.** Use WSL; `src/wsl/run_*.sh` run a script in the right environment. See [docs/running.md](docs/running.md).

## Quick start

```bash
# checks (FEniCS env)
bash src/wsl/run_fenics.sh src/tz_cell/test_growth_forms.py
bash src/wsl/run_fenics.sh src/static/test_pressure_partition.py
bash src/wsl/run_fenics.sh src/static/test_growth_metrics.py
```

To produce the TZ-cell results and figures, run the pipeline (meshes → apoplast → calibration → transport → FEM → figures) in the order of the table in [docs/running.md](docs/running.md#tz-cell-model-srctz_cell).

## Requirements

- Python 3.9 with FEniCS 2019.1.0, bvpy 1.3.1 and GMSH 4.11.
- Python 3.13 with openalea.mecha (`SoluteTransport`), for the transport parts.
- Optional: ParaView 5.11 (VTK output); R 4.3 (the superseded published pipeline only).

## Citation

The code: cite the Zenodo release you used (DOI badge at the top of this page).

The study:
> Oliver Betz, Wylie Tiernan, Kurtis Shipman, Graciela Veronica Castro, Roya Campos, Adrien Heymans, Olivia Hazelwood, Arif Ashraf, Stéphanie Robert, Cecilia Rodriguez-Furlan, **2025**. *Regulation of vacuole fusion, a pivotal mechanism mitigating salt-induced inhibition of root cell growth*. PREPRINT (Version 2) Research Square. doi:[https://doi.org/10.21203/rs.3.rs-5861118/v1](https://doi.org/10.21203/rs.3.rs-5861118/v1)

BVPy, used for the finite element models: Gacon F., Godin C., Ali O. (2021). BVPy: A FEniCS-based Python package to ease the expression and study of boundary value problems in Biology. *Journal of Open Source Software* 6, 2831. doi:[10.21105/joss.02831](https://doi.org/10.21105/joss.02831)

The MECHA model: Couvreur V., Faget M., Lobet G., Javaux M., Chaumont F., Draye X. (2018). Going with the flow: multiscale insights into the composite nature of water transport in roots. *Plant Physiology* 178, 1689–1703.
