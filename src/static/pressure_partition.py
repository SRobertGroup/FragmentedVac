"""
Round-2 revision: partition of turgor between the tonoplast and the cytoplasm.

alpha is the fraction of turgor P carried as a hydrostatic difference across
the tonoplast. The cytoplasm carries the rest, (1 - alpha) * P, as a
hydrostatic pressure that loads the wall through the wall/cytoplasm interface
(see src/function/vforms.py).

  alpha = 1 : the published model (tonoplast-driven limit)
  alpha = 0 : the reviewer's isosmotic protoplast, with no hydrostatic
              difference across the tonoplast

Parts (each writes its own CSV, so they can be run separately):
  main      : fused and vti11-like, every alpha x P
  jitter    : the five irregular nine-lobe arrangements, alpha in {0, 1},
              at P_REF
  occupancy : fused and fragmented at ~60 % vs ~70 % of the protoplast, at
              P_REF, alpha in {0, 1}
  softcyto  : alpha in {0, 1} at P_REF, sweeping the cytoplasm Young's
              modulus. This shows what the alpha = 0 residual depends on.

Usage:  bash src/wsl/run_fenics.sh src/static/pressure_partition.py [part ...]
"""

import os
import sys
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "function"))

import mesh_builder as mb
from run_model import build_mesh, solve, solve_ramp, count_inverted
from growth_metrics import (relative_growth, vacuole_perimeter, vacuole_area,
                            INITIAL_AREA)

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
CSV = os.path.join(REPO, "data/out/csv")
STUDY = os.path.join(REPO, "data/in/study")
P_REF = 0.075

ALPHAS = [0.0, 0.02, 0.05, 0.1, 0.25, 0.5, 0.75, 1.0]
# 0.0075 -> 0.08 MPa, as in Fig. 4l. The fused curve is extended to 0.11 MPa
# so that the turgor-equivalent of fragmentation can be interpolated rather
# than extrapolated.
PRESSURES = [round((i + 3) * 0.0025, 6) for i in range(30)]
PRESSURES_FUSED = PRESSURES + [round(0.08 + 0.0025 * i, 6) for i in range(1, 13)]


def _solve(dom, p, previous, **kw):
    """Warm start from the previous pressure, then fall back to ramps.

    A solution with folded (inverted) elements is rejected and retried by
    continuation; if every attempt folds, the last one is returned and tagged.
    """
    attempts = [("warm" if previous is not None else "cold",
                 lambda: solve(dom, p, initial_guess=previous, **kw))]
    attempts += [(f"ramp{n}", lambda n=n: solve_ramp(dom, p, steps=n, **kw))
                 for n in (16, 48)]
    folded = None
    for how, run in attempts:
        try:
            sol, _ = run()
        except RuntimeError:
            continue
        if count_inverted(sol) == 0:
            return sol, how
        folded = (sol, how + "_inverted")
    return folded if folded is not None else (None, "failed")


def _write(rows, name):
    out = os.path.join(CSV, name)
    pd.DataFrame(rows).to_csv(out, index=False)
    return out


def part_main():
    doms = {"hvac": build_mesh(os.path.join(REPO, "data/in/single_cell_hvac.geo")),
            "fvac": build_mesh(os.path.join(REPO, "data/in/single_cell_fvac.geo"))}
    rows = []
    for alpha in ALPHAS:
        for tag, dom in doms.items():
            perim = vacuole_perimeter(dom.mesh)
            previous = None
            grid = PRESSURES_FUSED if tag == "hvac" else PRESSURES
            for p in grid:
                sol, how = _solve(dom, p, previous, alpha=alpha)
                if sol is None:
                    print(f"  alpha={alpha:.2f} {tag} P={p:.4f}: no convergence",
                          flush=True)
                    previous = None
                    continue
                previous = sol
                g = relative_growth(sol)
                rows.append(dict(alpha=alpha, config=tag, P=p, rel_growth=g,
                                 tonoplast=perim, solver=how))
                print(f"  alpha={alpha:.2f} {tag} P={p:.4f} -> {100*g:.4f} % "
                      f"[{how}]", flush=True)
            # Checkpoint after every configuration.
            _write(rows, "pressure_partition.csv")
    out = _write(rows, "pressure_partition.csv")
    print(f"wrote {out}")


def part_jitter():
    from lib_fun import CustomDomainGmsh
    rows = []
    for i in range(5):
        path = os.path.join(STUDY, f"jitter_N9_{i}.msh")
        dom = CustomDomainGmsh(fname=path)
        for alpha in (0.0, 1.0):
            sol, how = _solve(dom, P_REF, None, alpha=alpha)
            g = relative_growth(sol) if sol is not None else float("nan")
            rows.append(dict(config=f"jitter_{i}", alpha=alpha, P=P_REF,
                             rel_growth=g, tonoplast=vacuole_perimeter(dom.mesh),
                             solver=how))
            print(f"  jitter_{i} alpha={alpha:.0f} -> {100*g:.4f} % [{how}]",
                  flush=True)
    print(f"wrote {_write(rows, 'pressure_partition_jitter.csv')}")


def part_occupancy():
    from lib_fun import CustomDomainGmsh
    protoplast = mb._protoplast_area()
    targets = {"occ60": 0.60 * protoplast, "occ70": mb.TARGET_VACUOLE_AREA}
    meshes = {}
    # Build every mesh first; gmsh and bvpy must not interleave gmsh sessions.
    for occ, target in targets.items():
        for cfg, lobes in (("hvac", mb.FUSED_LOBES),
                           ("fvac", mb.FRAGMENTED_LOBES)):
            path = os.path.join(STUDY, f"{occ}_{cfg}.msh")
            if not os.path.exists(path):
                mb.build_area_matched(path, lobes, target=target)
            meshes[(occ, cfg)] = path
    rows = []
    for (occ, cfg), path in meshes.items():
        dom = CustomDomainGmsh(fname=path)
        vac = vacuole_area(dom.mesh)
        for alpha in (0.0, 1.0):
            sol, how = _solve(dom, P_REF, None, alpha=alpha)
            g = relative_growth(sol) if sol is not None else float("nan")
            rows.append(dict(occupancy=occ, config=cfg, alpha=alpha, P=P_REF,
                             vacuole=vac, frac_protoplast=vac / protoplast,
                             rel_growth=g, tonoplast=vacuole_perimeter(dom.mesh),
                             solver=how))
            print(f"  {occ} {cfg} ({100*vac/protoplast:.1f} % of protoplast) "
                  f"alpha={alpha:.0f} -> {100*g:.4f} % [{how}]", flush=True)
    print(f"wrote {_write(rows, 'pressure_partition_occupancy.csv')}")


def part_softcyto():
    doms = {"hvac": build_mesh(os.path.join(REPO, "data/in/single_cell_hvac.geo")),
            "fvac": build_mesh(os.path.join(REPO, "data/in/single_cell_fvac.geo"))}
    rows = []
    for e_cyt in (0.01, 0.03, 0.1, 0.3, 1.0):
        young = {1: 100, 2: e_cyt, 3: e_cyt}
        for alpha in (0.0, 1.0):
            for tag, dom in doms.items():
                sol, how = _solve(dom, P_REF, None, alpha=alpha,
                                  young_by_label=young)
                g = relative_growth(sol) if sol is not None else float("nan")
                rows.append(dict(E_cyt=e_cyt, alpha=alpha, config=tag, P=P_REF,
                                 rel_growth=g, solver=how))
                print(f"  E_cyt={e_cyt} alpha={alpha:.0f} {tag} -> "
                      f"{100*g:.4f} % [{how}]", flush=True)
    print(f"wrote {_write(rows, 'pressure_partition_softcyto.csv')}")


PARTS = {"main": part_main, "jitter": part_jitter,
         "occupancy": part_occupancy, "softcyto": part_softcyto}

if __name__ == "__main__":
    for name in (sys.argv[1:] or list(PARTS)):
        print(f"\n=== {name} ===", flush=True)
        PARTS[name]()
