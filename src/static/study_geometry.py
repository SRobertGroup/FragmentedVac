"""
Geometry study for the revision: what actually drives the fragmentation effect,
and does interconnecting the lobes change it?

Every configuration holds the vacuolar area fixed at the published value
(pi * 2.8^2 = 24.6301 um^2, ~70% of the protoplast), so only shape varies.

  n-series      N = 1, 4, 9, 16, 25 equal lobes on a grid. Splitting a fixed
                area into N discs multiplies tonoplast length by exactly
                sqrt(N), giving a dose response of growth against membrane
                length at constant arrangement style. (Reviewer 1)
  vti11-like    the hand-placed irregular nine lobes of single_cell_fvac.geo.
  random        repeats of N = 9 at random packings, to separate arrangement
                from membrane length. (Reviewer 2, limitations)
  connected     the same nine lobes joined in-plane by tubules of two widths,
                area-matched by shrinking the lobes.

Usage:  python src/static/study_geometry.py [output.csv]
"""

import os
import random
import sys
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "function"))

import mesh_builder as mb
from run_model import solve, solve_ramp
from growth_metrics import (relative_growth, vacuole_perimeter, vacuole_area,
                            n_components, INITIAL_AREA)

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
MESH_DIR = os.path.join(REPO, "data/in/study")

# Low end and reference end of the manuscript's pressure range.
PRESSURES = [0.0075, 0.075]
N_RANDOM = 5


def configurations():
    """(name, family, lobes, edges, neck_width) for every geometry tested."""
    out = []
    for k in (1, 2, 3, 4, 5):
        out.append((f"grid_N{k*k}", "n-series", mb.grid_lobes(k), None, 0.0))
    out.append(("published_N9", "published", mb.FRAGMENTED_LOBES, None, 0.0))

    rng = random.Random(20260905)
    for i in range(N_RANDOM):
        out.append((f"jitter_N9_{i}", "arrangement",
                    mb.perturbed_lobes(mb.FRAGMENTED_LOBES, rng), None, 0.0))

    # Interconnected: the same lobes pulled together until they merge into one
    # continuous lumen. Tubule-based networks were tried first and do not
    # converge -- see the note in mesh_builder on reentrant corners.
    for f in (0.90, 0.85, 0.80):
        out.append((f"merged_f{f:.2f}", "connected",
                    mb.contracted_lobes(mb.FRAGMENTED_LOBES, f), None, 0.0))
    return out


def main(out_csv):
    os.makedirs(MESH_DIR, exist_ok=True)
    configs = configurations()

    # Build every mesh first: gmsh and bvpy both drive gmsh sessions, so do not
    # interleave meshing with solving.
    built = []
    for name, family, lobes, edges, w in configs:
        path = os.path.join(MESH_DIR, f"{name}.msh")
        if edges:
            area, scale = mb.build_area_matched(path, lobes, edges, w,
                                                mesh_size=0.05)
        else:
            area = mb.build(path, lobes, edges, w, mesh_size=0.05)
            scale = 1.0
        built.append((name, family, path, area, scale))
        print(f"  meshed {name:18s} vac_area={area:8.4f}  scale={scale:.4f}",
              flush=True)

    from lib_fun import CustomDomainGmsh

    rows = []
    for name, family, path, occ_area, scale in built:
        dom = CustomDomainGmsh(fname=path)
        perim = vacuole_perimeter(dom.mesh)
        area = vacuole_area(dom.mesh)
        comps = n_components(dom.mesh)
        print(f"\n[{name}] cells={dom.mesh.num_cells()} "
              f"tonoplast={perim:8.4f} um  vac={area:7.4f} um^2 "
              f"({100*area/INITIAL_AREA:.1f}% of cell)  cyto_components={comps}",
              flush=True)

        if comps > 1:
            # An interconnected vacuole spanning a 2D section cuts the cytoplasm
            # into pockets. Those carry pressure on their boundary with no
            # Dirichlet constraint, so they are unconstrained floating bodies and
            # there is nothing to solve. Recorded rather than skipped: this is
            # the answer to whether a 2D model can represent such a morphology.
            print("   cytoplasm disconnected -- not solvable in 2D", flush=True)
            for p in PRESSURES:
                rows.append(dict(name=name, family=family, P=p, tonoplast=perim,
                                 vacuole=area, lobe_scale=scale,
                                 rel_growth=float("nan"), solver="disconnected",
                                 cyto_components=comps))
            continue

        previous = None
        for p in PRESSURES:
            how, g = "failed", float("nan")
            try:
                sol, _ = solve(dom, p, initial_guess=previous)
                how = "direct"
            except RuntimeError:
                try:
                    sol, _ = solve_ramp(dom, p, steps=16)
                    how = "ramp"
                except RuntimeError:
                    sol = None
            if sol is not None:
                previous = sol
                g = relative_growth(sol)
            rows.append(dict(name=name, family=family, P=p, tonoplast=perim,
                             vacuole=area, lobe_scale=scale, rel_growth=g,
                             solver=how, cyto_components=comps))
            print(f"   P={p:.4f} -> {100*g:.4f} %  [{how}]", flush=True)

    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    df.to_csv(out_csv, index=False)
    print(f"\nwrote {out_csv}")

    for p in PRESSURES:
        s = df[df.P == p].sort_values("tonoplast")
        print(f"\n=== P = {p} MPa ===")
        print(s[["name", "family", "tonoplast", "vacuole", "rel_growth"]]
              .to_string(index=False,
                         float_format=lambda v: f"{v:.4f}"))


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        REPO, "data/out/csv/geometry_study.csv")
    main(out)
