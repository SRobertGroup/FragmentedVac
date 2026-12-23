# Verification note — corrected area measurement

**For independent check before submission.** This documents the correction to the
deformed-area measurement, the evidence that the new method is right, and how to
reproduce every number in the response letter.

Everything below runs in the `fracvac_env` environment
(`mamba env create -f conda/fracvac_env.yaml`). No ParaView or R is required —
that was the point of the change.

---

## 1. What was wrong

`src/static/analysis.R` measured the deformed cell by exporting the mesh to a point
cloud in ParaView and rebuilding the outline with an alpha-shape (a concave-hull
reconstruction). Lines 43–45:

```r
if(config == "fvac"){
  a = 5
}else{a = 3}
```

**The alpha parameter differed between the two configurations.** The fragmented
cell's deformed outline is scalloped — each lobe bulges the free wall
separately — and a larger alpha bridges those concavities, returning too large
an area. The fused cell's outline is a single smooth bulge, so `a = 3` measured
it accurately.

The consequence is one-sided: the fragmented growth values are inflated, the
fused ones are not.

## 2. The replacement

`src/function/growth_metrics.py`. Lateral displacement is pinned on both side
walls, so the deformed outline is bounded exactly by *x* = −0.2 and *x* = 6.2.
Its four sides are therefore walked in order (bottom → right → top → left, each
sorted along its own axis) and the enclosed area comes from the shoelace
formula. The displacement field is **P1**, so the deformed boundary is exactly
the polygon through the displaced vertices and the result is exact, not
approximate.

## 3. Evidence the new method is correct

| check | expected | obtained |
|---|---|---|
| Undeformed mesh, fused | 40.96 µm² | 40.960000 (error 3.6 × 10⁻¹⁴) |
| Undeformed mesh, fragmented | 40.96 µm² | 40.960000 (error 2.6 × 10⁻¹³) |
| Signed area both configurations | > 0 (simple, CCW polygon) | +43.23, +43.49 |
| Published **fused** curve, all 30 pressures | matches | max deviation 0.0007 pp |
| Tonoplast perimeter, fused | 2π(2.8) = 17.5929 | 17.5927 |
| Tonoplast perimeter, fragmented | 2πΣrᵢ = 52.2133 | 52.2054 |
| Vacuolar area, fused | π(2.8)² = 24.6301 | 24.6290 |

**Independent cross-check.** The outline area was confirmed a second way, by a
route sharing no code with the boundary walk: summing deformed triangle areas
cell by cell and adding the deformed vacuole areas. The two agree, and the
implied deformations are physically sensible — cytoplasm compresses 2.1 % (fused)
and 2.8 % (fragmented), vacuoles expand 10.6 % and 12.1 %.

**The old and new methods agree where they should.** Below ~0.03 MPa, where
deformation is small and the outline is still nearly smooth, the alpha-shape and
the exact method agree to < 0.001 pp for *both* configurations. They diverge only
as the fragmented outline becomes scalloped.

## 4. Reproducing the numbers

```bash
mamba activate fracvac_env
python src/static/sweep_pressure.py          # -> data/out/csv/results_exact.csv
python src/static/equal_force_control.py     # -> data/out/csv/equal_force_control.csv
python src/static/study_geometry.py          # -> data/out/csv/geometry_study.csv
python src/static/make_figures.py            # -> data/out/figures/
```

`src/function/run_model.py` holds the boundary conditions and material
assignment, unchanged from the published notebook except that the pressure can
now be applied incrementally (`solve_ramp`) for geometries Newton cannot reach in
one step. Continuation is a solver strategy only, not a change of model: on the
fragmented mesh, ramping in 8 or 16 steps gives 6.2081 %, identical to the
single-shot solve to four decimals.

## 5. Points a referee may raise, and what we know

- **The fragmented configuration has no converged solution at 0.08 MPa.** It
  fails from a warm start at 0.0775 MPa and from a full ramp. This is why the
  original `results.csv` also has no fvac point there, and why both curves are
  plotted to 0.0775 MPa. The Methods should state the range actually computed.
- **Mesh dependence.** Regenerating the published geometries through the new
  programmatic mesher reproduces the fused case exactly (5.5489 %) and the
  fragmented case to +0.03 pp (6.2081 vs 6.1766 %), so configuration-to-mesh
  variation is roughly 0.03 pp — an order of magnitude below the effect being
  claimed (0.63 pp), but worth stating.
- **The published meshes are not matched in element count** (18 101 fused vs
  12 191 fragmented). The new mesher produces comparable counts (~16 000) and
  gives the same answers.

## 6. The open scientific question

The manuscript attributes the effect to total tonoplast length
(*F* = *P* × *L*, L316–319). **The simulations do not support this**, and the
response letter no longer claims it:

- Growth is not monotonic in tonoplast length. Four lobes carry twice the
  membrane of a fused vacuole and grow *less*.
- At fixed membrane length (~52.2 µm) and fixed area, rearranging nine lobes
  moves growth by about as much as fragmentation itself does.
- A regular 3 × 3 lattice of nine lobes performs no better than the fused
  vacuole, while every irregular nine-lobe arrangement tested does.

What **is** supported, and what the letter claims:

1. At equal *pressure*, a fragmented vacuole sustains more elongation than a
   fused one, at every pressure tested.
2. This requires equal pressure, not equal force: at matched total force the
   fragmented cell grows *less* (3.29 % vs 5.55 %), so distributing load is not
   intrinsically better — the same pressure simply acts on ~3× more membrane.
3. The result is robust to arrangement among irregular packings (five replicates,
   all exceeding the fused case).

Points to confirm: whether we are comfortable stating the mechanism as
geometric-but-not-reducible-to-membrane-length, and whether the corrected values
should be presented as a correction in the response letter (current draft) or
also flagged to the editor.

---

*Prepared during revision, 2026. Contact A. Heymans for the analysis code.*
