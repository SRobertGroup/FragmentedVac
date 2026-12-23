"""
Equal-pressure vs equal-force control.

Usage:  python src/static/equal_force_control.py
"""

import os
import sys
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "function"))

from run_model import build_mesh, solve
from growth_metrics import relative_growth, vacuole_perimeter, vacuole_area

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
P_REF = 0.075


def main():
    fused = build_mesh(os.path.join(REPO, "data/in/single_cell_hvac.geo"))
    frag = build_mesh(os.path.join(REPO, "data/in/single_cell_fvac.geo"))

    L_fused = vacuole_perimeter(fused.mesh)
    L_frag = vacuole_perimeter(frag.mesh)
    ratio = L_frag / L_fused
    p_matched = P_REF * L_fused / L_frag

    print(f"tonoplast length  fused {L_fused:.4f} um   "
          f"fragmented {L_frag:.4f} um   ratio {ratio:.4f}")
    print(f"vacuolar area     fused {vacuole_area(fused.mesh):.4f}   "
          f"fragmented {vacuole_area(frag.mesh):.4f} um^2")
    print(f"force-matched fragmented pressure = {p_matched:.6f} MPa\n")

    rows = []
    for name, dom, p, basis in [
            ("fused", fused, P_REF, "reference"),
            ("fragmented", frag, P_REF, "equal pressure"),
            ("fragmented", frag, p_matched, "equal force")]:
        sol, _ = solve(dom, p)
        g = relative_growth(sol)
        L = vacuole_perimeter(dom.mesh)
        rows.append(dict(config=name, basis=basis, P=p, tonoplast=L,
                         total_load=p * L, rel_growth=g))
        print(f"  {name:11s} {basis:15s} P={p:.6f}  "
              f"P*L={p*L:.4f}  growth={100*g:.4f} %")

    df = pd.DataFrame(rows)
    out = os.path.join(REPO, "data/out/csv/equal_force_control.csv")
    df.to_csv(out, index=False)
    print(f"\nwrote {out}")

    fused_g = df[df.basis == "reference"].rel_growth.iloc[0]
    eqf = df[df.basis == "equal force"].rel_growth.iloc[0]
    eqp = df[df.basis == "equal pressure"].rel_growth.iloc[0]
    print(f"\nat equal pressure : fragmented {100*eqp:.4f} % vs fused "
          f"{100*fused_g:.4f} %  ({100*(eqp-fused_g):+.4f} pp)")
    print(f"at equal force    : fragmented {100*eqf:.4f} % vs fused "
          f"{100*fused_g:.4f} %  ({100*(eqf-fused_g):+.4f} pp)")


if __name__ == "__main__":
    main()
