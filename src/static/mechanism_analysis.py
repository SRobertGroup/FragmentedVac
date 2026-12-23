"""
What geometric quantity actually predicts growth?

The manuscript attributes the fragmentation effect to total tonoplast length
(F = P x L). The geometry study contradicts that: four lobes carry twice the
membrane of a fused vacuole yet grow less, and at fixed membrane length the
arrangement of nine lobes changes growth more than fragmentation itself does.

This scores candidate geometric predictors against the simulated growth. The
lateral walls are pinned, so only the free transverse (top and bottom) walls can
move, and the working hypothesis is that what matters is how much tonoplast sits
close to those free walls.

Usage:  python src/static/mechanism_analysis.py
"""

import math
import os
import random
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "function"))
import mesh_builder as mb

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
DY = mb.INNER[3]          # protoplast height, 6 um
N_RANDOM = 5


def lobe_sets():
    """Rebuild exactly the configurations study_geometry.py solved."""
    sets = {f"grid_N{k*k}": mb.grid_lobes(k) for k in (1, 2, 3, 4, 5)}
    sets["published_N9"] = mb.FRAGMENTED_LOBES
    rng = random.Random(20260905)          # same seed as study_geometry
    for i in range(N_RANDOM):
        sets[f"jitter_N9_{i}"] = mb.perturbed_lobes(mb.FRAGMENTED_LOBES, rng)
    return sets


def wall_conductance(lobes, n_samples=2000):
    """Load transmission to the two free (transverse) walls.

    Only the top and bottom walls can move; the lateral walls are pinned. For a
    vertical column at position x, the thrust of the vacuole below reaches the
    free wall through a cytoplasm layer of thickness t(x) and then the wall
    itself. Treating those as springs in series, the transmitted stiffness per
    unit length goes as

        1 / (t(x)/E_cyto + t_wall/E_wall)

    which, in units of E_cyto and with t_wall = 0.2 um and E_wall/E_cyto = 100,
    is 1/(t(x) + 0.002). Integrating along both free walls gives a single number
    for how well a given vacuole geometry is placed to drive elongation. Note
    this rewards vacuole close to the free walls and, unlike total tonoplast
    length, penalises membrane parked against the pinned lateral walls.
    """
    x0, y0, dx, dy, _ = mb.INNER
    xs = np.linspace(x0, x0 + dx, n_samples)
    cx = np.array([l[0] for l in lobes])
    cy = np.array([l[1] for l in lobes])
    r = np.array([l[2] for l in lobes])

    # for each sample column, the highest and lowest vacuole surface
    dxs = xs[:, None] - cx[None, :]
    inside = np.abs(dxs) < r[None, :]
    half = np.sqrt(np.maximum(r[None, :] ** 2 - dxs ** 2, 0.0))

    top_surf = np.where(inside, cy[None, :] + half, -np.inf).max(axis=1)
    bot_surf = np.where(inside, cy[None, :] - half, np.inf).min(axis=1)

    t_top = np.where(np.isfinite(top_surf), (y0 + dy) - top_surf, dy)
    t_bot = np.where(np.isfinite(bot_surf), bot_surf - y0, dy)
    t_top = np.maximum(t_top, 0.0)
    t_bot = np.maximum(t_bot, 0.0)

    series = 0.2 / 100.0            # wall thickness / stiffness ratio
    g = 1.0 / (t_top + series) + 1.0 / (t_bot + series)
    return float(np.trapz(g, xs))


def predictors(lobes):
    """Geometric summaries of one configuration."""
    r = np.array([l[2] for l in lobes])
    y = np.array([l[1] for l in lobes])

    perimeter = float(2 * np.pi * r.sum())
    area = float(np.pi * (r ** 2).sum())

    # gap of cytoplasm between each lobe and the nearer free (transverse) wall
    gap = np.minimum(y - r, DY - (y + r))
    gap = np.maximum(gap, 1e-6)

    return dict(
        tonoplast=perimeter,
        area=area,
        n_lobes=len(lobes),
        min_gap=float(gap.min()),
        mean_gap=float(gap.mean()),
        # thin-layer compliance: a lobe pushes the free wall through a
        # cytoplasm layer of thickness `gap`, so its leverage scales inversely
        sum_r_over_gap=float((r / gap).sum()),
        sum_r2_over_gap=float((r ** 2 / gap).sum()),
        # how much tonoplast sits within one lobe radius of a free wall
        near_wall_tonoplast=float(2 * np.pi * r[gap < r].sum()),
        wall_conductance=wall_conductance(lobes),
    )


def main():
    df = pd.read_csv(os.path.join(REPO, "data/out/csv/geometry_study.csv"))
    df = df.dropna(subset=["rel_growth"])
    sets = lobe_sets()

    rows = []
    for _, row in df.iterrows():
        if row["name"] not in sets:
            continue
        p = predictors(sets[row["name"]])
        p.update(name=row["name"], family=row["family"], P=row["P"],
                 growth=row["rel_growth"] * 100)
        rows.append(p)
    out = pd.DataFrame(rows)

    cols = ["tonoplast", "n_lobes", "mean_gap", "near_wall_tonoplast",
            "wall_conductance"]
    for p in sorted(out.P.unique()):
        s = out[out.P == p]
        print(f"\n=== P = {p} MPa  (n = {len(s)}) ===")
        print(s[["name", "tonoplast", "wall_conductance",
                 "growth"]].to_string(index=False,
                                      float_format=lambda v: f"{v:.3f}"))
        print("\n  Pearson r against growth:")
        for c in cols:
            if s[c].std() == 0:
                continue
            print(f"    {c:22s} r = {np.corrcoef(s[c], s.growth)[0,1]:+.3f}")

    path = os.path.join(REPO, "data/out/csv/mechanism_predictors.csv")
    out.to_csv(path, index=False)
    print(f"\nwrote {path}")


if __name__ == "__main__":
    main()
