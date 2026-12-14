"""
Regenerate the turgor-pressure sweep (Fig. 4l) with an exact area metric.

Supersedes the ParaView -> ImageJ -> R alpha-shape chain in analysis.R, which
used a different alpha parameter per configuration (a=5 for fragmented, a=3 for
fused); the larger alpha bridges concavities in the wavier fragmented outline
and inflates its area. Areas here are computed exactly from the P1 outline.

Usage:  python src/static/sweep_pressure.py [output.csv]
"""

import os
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "function"))

from run_model import build_mesh, solve, solve_ramp
from growth_metrics import (relative_growth, deformed_area, vacuole_perimeter,
                            vacuole_area, INITIAL_AREA)

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
CONFIGS = {"hvac": "single_cell_hvac.geo",   # fused
           "fvac": "single_cell_fvac.geo"}   # fragmented

# 0.0075 -> 0.08 MPa, matching the range quoted in the manuscript.
PRESSURES = [round((i + 3) * 0.0025, 6) for i in range(30)]


def main(out_csv):
    rows = []
    for tag, geo in CONFIGS.items():
        dom = build_mesh(os.path.join(REPO, "data/in", geo))
        perim = vacuole_perimeter(dom.mesh)
        vac = vacuole_area(dom.mesh)
        print(f"\n[{tag}] cells={dom.mesh.num_cells()} "
              f"tonoplast={perim:.4f} um  vacuole={vac:.4f} um^2 "
              f"occupancy={100*vac/INITIAL_AREA:.1f}% of cell", flush=True)

        # Walk the sweep in increasing pressure, seeding each solve from the
        # previous converged state. The fragmented mesh does not converge cold
        # at 0.08 MPa, which is why the committed notebook stopped at 0.075 and
        # results.csv has no fvac point there.
        previous = None
        for p in PRESSURES:
            try:
                sol, _ = solve(dom, p, initial_guess=previous)
                how = "warm" if previous is not None else "cold"
            except RuntimeError:
                try:
                    sol, _ = solve_ramp(dom, p, steps=16)
                    how = "ramp"
                except RuntimeError:
                    # The fragmented configuration has no converged equilibrium
                    # at 0.08 MPa, from a warm start at 0.0775 or from a full
                    # ramp. This is why the pre-print results.csv also has no
                    # fvac point there.
                    print(f"  P={p:.4f} MPa -> no convergence, skipped",
                          flush=True)
                    continue
            previous = sol
            rg = relative_growth(sol)
            rows.append(dict(config=tag, P=p, area=deformed_area(sol),
                             rel_growth=rg, tonoplast=perim, vacuole=vac,
                             solver=how))
            print(f"  P={p:.4f} MPa -> {100*rg:.4f} %  [{how}]", flush=True)

    df = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(out_csv), exist_ok=True)
    df.to_csv(out_csv, index=False)
    print(f"\nwrote {out_csv}")

    piv = df.pivot(index="P", columns="config", values="rel_growth") * 100
    piv["advantage_pp"] = piv["fvac"] - piv["hvac"]
    piv["ratio"] = piv["fvac"] / piv["hvac"]
    print("\n" + piv.to_string(float_format=lambda v: f"{v:.4f}"))


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(
        REPO, "data/out/csv/results_exact.csv")
    main(out)
