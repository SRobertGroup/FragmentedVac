# Na⁺ fluxes in the TZ-cell model

This page lists every Na⁺ flux in the TZ-cell model: where Na⁺ moves, the equation, the units, and what each flux depends on. Code: [`src/tz_cell/cell_osmo.py`](../src/tz_cell/cell_osmo.py) (`CellOsmo.__init__` sets the constants, `CellOsmo.fluxes` computes the fluxes). NaCl arrival in the walls: [`src/tz_cell/apoplast_nacl.py`](../src/tz_cell/apoplast_nacl.py). The rest of the model is in [tz_cell_model.md](tz_cell_model.md).

![How tonoplast area changes Na⁺ handling and turgor](img/na_sequestration.svg)

## Compartments and pathways

```
 soil (75 mM NaCl from t = 1 h)
   │  advection + diffusion in the cell-wall network (MECHA)
   ▼
 apoplast at the cell, c_A(t)            ← boundary value, never depleted
   │ J_in (GHK influx)      ▲ J_SOS1,pm (SOS1 export)
   ▼                        │
 cytosol, n_C, c_C, V_C ────┘
   │ J_NHX + J_SOS1,t (Na⁺/H⁺ exchange)     ▲ J_leak (passive, either way)
   ▼                                        │
 vacuole, n_V, c_V, V_V ────────────────────┘
```

Cl⁻ is not followed separately. Na⁺ is assumed to move with one Cl⁻, so each mM of Na⁺ adds 2 × 0.93 osmoles of NaCl to the osmotic pressure.

## Units and conventions

| Quantity | Symbol | Unit in the code |
|---|---|---|
| Amount of Na⁺ | n_C, n_V | mol |
| Concentration | c_A, c_C, c_V | mM (= mol m⁻³) |
| Volume | V_C, V_V | µm³ (×10⁻¹⁸ to m³) |
| Area | A_pm, A_t | µm² (×10⁻¹² to m² inside the fluxes) |
| Permeability | P_Na, P_tl | m s⁻¹ |
| Transport capacity per area | V_sos, V_nhx, V_sos,t | mol m⁻² s⁻¹ |
| Half-saturation constant | K_sos, K_nhx | mM |
| Flux | J | mol s⁻¹ (multiplied by 3600 to integrate in hours) |

A flux in mol s⁻¹ is m s⁻¹ × m² × mol m⁻³ for the permeability terms, and mol m⁻² s⁻¹ × m² for the transporter terms. For reading the numbers below, 1 fmol h⁻¹ = 2.78 × 10⁻¹⁹ mol s⁻¹.

## Balance equations

```
dn_C/dt = J_in − J_SOS1,pm − J_NHX − J_SOS1,t − J_leak
dn_V/dt =                     J_NHX + J_SOS1,t + J_leak
c_C = n_C / V_C,   c_V = n_V / V_V
```

The model tracks amounts, not concentrations. Concentrations also change when water moves: V_C and V_V change with the water flows J_m and J_t (see [tz_cell_model.md](tz_cell_model.md), section 3), which dilutes or concentrates the Na⁺ already there.

Only J_in and J_SOS1,pm cross the plasma membrane, so only they change the Na⁺ content of the whole cell:

```
d(n_C + n_V)/dt = J_in − J_SOS1,pm
```

## The fluxes

### 1. Apoplast: NaCl arrival, c_A(t)

| | |
|---|---|
| Where | from the soil through the root's cell-wall network to the wall of the modelled cell |
| Equation | c_A(t) = 75 mM × c_rel,cortex(t − 1 h), and 0 before the salt step at 1 h |
| Units | mM |
| Depends on | time only |
| Source | MECHA `SoluteTransport` on the Arabidopsis cross-section: advection with the water flow of MECHA's default scenario, and diffusion with D_wall = 0.2 × 1.33 × 10⁻⁹ m² s⁻¹. Walls in contact with the soil are held at 75 mM; membranes and plasmodesmata carry no solute. The result is the mean of the cortical cells' walls, stored in `apoplast_nacl.csv` |
| Timing | 63 % of 75 mM after 18 s, 95 % after about 2 min |

The apoplast is a boundary condition: the cell's uptake does not deplete it.

### 2. Plasma membrane influx, J_in (apoplast → cytosol)

Passive entry through non-selective cation channels, written as a Goldman–Hodgkin–Katz flux at a fixed membrane potential:

```
J_in = P_Na · A_pm · (g_in · c_A − g_out · c_C)
ν = F·V_m / (R·T) = −4.75          (V_m = −120 mV, T = 293.15 K)
g_in  = −ν / (1 − e^ν)      = 4.79
g_out = −ν·e^ν / (1 − e^ν)  = 0.041
```

| | |
|---|---|
| Units | P_Na in m s⁻¹, A_pm in m², c in mol m⁻³, so J_in in mol s⁻¹ |
| Depends on | c_A(t); c_C (very weakly); A_pm(L), which grows with the cell |
| P_Na | 2.3 × 10⁻¹¹ m s⁻¹. It is set so that the initial influx at c_C = 0 and 75 mM equals the loading rate `na_load_mM_h` = 10 mM h⁻¹ of the initial cell volume: P_Na = load / (A_pm,0 · g_in · 75 mM), with load = 10 mM h⁻¹ × V_0 = 1.38 × 10⁻¹⁷ mol s⁻¹ |
| Area | A_pm = 2πaL + 2πa², with a = 7.3 µm (1693 µm² at L = 29.6 µm) |

At −120 mV the inward coefficient g_in is 115 times the outward one, g_out (e^−ν), and c_A is several times c_C, so raising c_C from 2 to 19 mM lowers J_in by only 0.2 %. Sequestration therefore does not pull more Na⁺ in. Results at −150 and −180 mV differ by less than 0.02 percentage points.

### 3. SOS1 export at the plasma membrane, J_SOS1,pm (cytosol → apoplast)

```
J_SOS1,pm = A_pm · V_sos · c_C / (K_sos + c_C)
V_sos = f_pm · sos1_ratio · load / A_pm,0
```

| | |
|---|---|
| Units | V_sos in mol m⁻² s⁻¹; J in mol s⁻¹ |
| Depends on | c_C (saturating); A_pm(L) |
| Parameters | `sos1_ratio` = 0.5 (capacity = half the initial influx), K_sos = 10 mM (22.8 mM tested), `sos1_pm_frac` f_pm = 1 in the reference |
| Value | V_sos = 4.1 × 10⁻⁹ mol m⁻² s⁻¹ (4.1 nmol m⁻² s⁻¹) |

This is the only active route out of the cell, and the only flux whose rate depends on c_C strongly enough to matter. It is what turns lower cytosolic Na⁺ into more Na⁺ kept in the cell.

### 4. NHX sequestration at the tonoplast, J_NHX (cytosol → vacuole)

```
J_NHX = A_t · V_nhx · c_C / (K_nhx + c_C)
V_nhx = nhx_ratio · load / A_t,0(fused)
```

| | |
|---|---|
| Units | V_nhx in mol m⁻² s⁻¹; J in mol s⁻¹ |
| Depends on | c_C (saturating); **A_t**, the tonoplast area |
| Parameters | `nhx_ratio` = 1 (the fused vacuole's capacity = the initial influx), K_nhx = 10 mM (42 mM tested) |
| Value | V_nhx = 9.4 × 10⁻⁹ mol m⁻² s⁻¹ |

V_nhx is a capacity **per unit area**, set once from the fused cell (A_t,0 = 1460 µm²) and used for both geometries. The tubulated vacuole has 4.3 times the area (6226 µm² at the start), so 4.3 times the total capacity. This is the only place where vacuole shape enters the model.

Tonoplast area: A_t = κ · (P₂D/A₂D) · V_V, with κ = 1.75 and the 2D perimeter-to-area ratio of the mesh (0.2406 µm⁻¹ fused, 1.0256 µm⁻¹ tubulated). It grows with the vacuole volume.

### 5. SOS1 on the tonoplast, J_SOS1,t (cytosol → vacuole)

```
J_SOS1,t = A_t · V_sos,t · c_C / (K_sos + c_C)
V_sos,t = (1 − f_pm) · sos1_ratio · load / A_t,0(fused)
```

| | |
|---|---|
| Depends on | c_C; A_t |
| Reference | zero (f_pm = 1) |
| Used in | `cell_osmo.py sos1loc` (Supplemental Fig. S11d), where f_pm goes from 1 to 0 |

In root meristem cells most SOS1 is on prevacuoles and the tonoplast and moves Na⁺ into the vacuole (Ramakrishna et al. 2025, Nature 637: 1228). Moving SOS1 here keeps its total capacity but turns export into sequestration, with the same kinetics, scaling with tonoplast area like NHX.

### 6. Tonoplast leak, J_leak (cytosol → vacuole, either sign)

```
J_leak = P_tl · A_t · (c_C − c_V)
P_tl = 10⁻³ · P_Na = 2.3 × 10⁻¹⁴ m s⁻¹
```

| | |
|---|---|
| Depends on | c_C − c_V; A_t |
| Sign | counted cytosol → vacuole like the other tonoplast fluxes; it is negative, i.e. Na⁺ leaks back to the cytosol, once c_V > c_C |
| Size | under 0.04 fmol h⁻¹, against about 50 fmol h⁻¹ for the other fluxes; it is negligible |

Before 18 Dec 2026 the code had this flux with the opposite sign, so the leak ran up the gradient. Correcting it changed the tubulated − fused length gain from 3.2609 % to 3.2600 %; no reported number changed.

## How Na⁺ feeds back on water and turgor

Na⁺ (with Cl⁻) counts in the osmotic pressures:

```
π_A = RT · 2φ · c_A · σ           (σ = 1, φ = 0.93)
π_C = RT · (c_os,C + 2φ · c_C)
π_V = RT · (c_os,V + 2φ · c_V)
RT = 2.44 × 10⁻³ MPa per mM at 20 °C,  so 1 mM NaCl ≈ 4.5 × 10⁻³ MPa
```

- **The salt step.** π_A rises by 0.34 MPa at 75 mM. Water leaves the cell and turgor falls from 0.5 to 0.18 MPa within minutes.
- **Recovery.** Turgor returns above the yield threshold (0.3 MPa) only as Na⁺ accumulates: about 27 mM of extra NaCl in the cell raises turgor by the 0.12 MPa needed, ignoring the small volume change.
- **Water between cytosol and vacuole** re-equilibrates within seconds, so turgor depends on the Na⁺ in the whole cell, not on how it is split between cytosol and vacuole.

## What each flux depends on

| Flux | Direction | c_A | c_C | c_V | A_pm (cell length) | A_t (tonoplast area) | Vacuole shape |
|---|---|---|---|---|---|---|---|
| c_A(t) | soil → cell wall | (is c_A) | | | | | |
| J_in | apoplast → cytosol | ✓ linear | weak | | ✓ | | |
| J_SOS1,pm | cytosol → apoplast | | ✓ saturating | | ✓ | | |
| J_NHX | cytosol → vacuole | | ✓ saturating | | | ✓ | ✓ through A_t |
| J_SOS1,t | cytosol → vacuole | | ✓ saturating | | | ✓ | ✓ through A_t |
| J_leak | cytosol ↔ vacuole | | ✓ | ✓ | | ✓ | ✓ through A_t |

All transporter capacities and P_Na scale with `na_load_mM_h`, so changing the loading rate (Supplemental Fig. S11c) keeps their ratios fixed.

## Typical values (75 mM NaCl, reference parameters)

From `data/out/tz_cell/cell_osmo_timecourse.csv`, in fmol h⁻¹:

| | Fused, 0.5 h after NaCl | Fused, 5 h | Tubulated, 0.5 h | Tubulated, 5 h |
|---|---|---|---|---|
| J_in | 54 | 55 | 54 | 57 |
| J_SOS1,pm | 12 | 18 | 5.6 | 5.2 |
| J_NHX | 25 | 39 | 49 | 51 |
| c_C (mM) | 8.2 | 18.6 | 2.6 | 2.3 |
| c_V (mM) | 2.2 | 39.6 | 5.2 | 53.6 |

For scale, J_in is about 8 nmol m⁻² s⁻¹ of plasma membrane. Shabala and Lew (2002) measured net K⁺, Cl⁻ and Na⁺ uptake of 30–80 nmol m⁻² s⁻¹ in Arabidopsis root epidermal cells after osmotic stress.

## Why cytosolic Na⁺ levels off but vacuolar Na⁺ does not

- **Cytosol.** c_C rises until export and sequestration together match the influx: J_in = J_SOS1,pm + J_NHX (+ J_SOS1,t). With equal K = 10 mM this gives c_C ≈ K · J_in / (V_max − J_in), where V_max is the summed capacity of SOS1 and NHX. The fused cell has V_max ≈ 1.6 × J_in, so c_C ≈ 17–19 mM. The tubulated cell has V_max ≈ 5 × J_in, so c_C ≈ 2 mM.
- **Vacuole.** Once the cytosol is steady, everything that enters and is not exported goes to the vacuole: J_in − J_SOS1,pm, about 37 fmol h⁻¹ (fused) and 51 fmol h⁻¹ (tubulated). Between 3 and 6 h the vacuolar concentration rises by 8.5 mM h⁻¹ (fused) and 10 mM h⁻¹ (tubulated), and it does not stop, because nothing in the model limits it:
  - J_in is fixed by V_m = −120 mV and barely depends on c_C;
  - SOS1 at the plasma membrane (0.5 × the initial influx) can never balance the influx alone;
  - there is no regulation: no depolarisation, no channel closure, no SOS2/SOS3 activation, no feedback from turgor or toxicity.
- As a result, turgor overshoots P₀ at loading rates of 30 mM h⁻¹ and above (Supplemental Fig. S11c). A real cell would slow uptake once turgor has recovered.

## What is not modelled

- Na⁺ binding to the cell wall (pectin). Ramakrishna et al. (2025) see Na⁺ held in meristem walls at low NaCl.
- Depletion of the apoplast by uptake; Na⁺ movement through plasmodesmata.
- K⁺, H⁺ and the energetics of Na⁺/H⁺ exchange (pH gradients, V-ATPase).
- Changes in membrane potential, and regulation of SOS1, NHX or channels.
- Cl⁻ as a separate ion.
- Na⁺ toxicity: cytosolic Na⁺ does not affect growth in the model.
