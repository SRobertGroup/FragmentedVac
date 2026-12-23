"""
Validation of the cytoplasmic-pressure (alpha) extension of the FEM.

  1. Boundary conditions: exactly one node per lateral wall is pinned in y,
     and both lateral walls are free to move in y (round-2 fix; the
     published runs clamped the whole left wall, see run_model.mid_height_nodes).
  2. alpha = 0: the 'volume' and 'interface' formulations agree.
  3. alpha = 0 with a very soft cytoplasm: fused and fragmented converge,
     since the wall then sees the same uniform pressure whatever the vacuole.
  4. alpha = 0 at two mesh resolutions.

Usage:  bash src/wsl/run_fenics.sh src/static/test_pressure_partition.py
"""

import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "function"))

import numpy as np
import fenics as fe
from run_model import build_mesh, solve, solve_ramp, mid_height_nodes
from growth_metrics import relative_growth

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
P = 0.075
GEO = {"hvac": "data/in/single_cell_hvac.geo",
       "fvac": "data/in/single_cell_fvac.geo"}


def grow(dom, p, **kw):
    try:
        sol, _ = solve(dom, p, **kw)
    except RuntimeError:
        sol, _ = solve_ramp(dom, p, steps=16, **kw)
    return relative_growth(sol)


def main():
    doms = {k: build_mesh(os.path.join(REPO, g)) for k, g in GEO.items()}
    ok = True

    print("1. boundary conditions (alpha = 1)")
    for k, dom in doms.items():
        xy = dom.mesh.coordinates()
        V = fe.VectorFunctionSpace(dom.mesh, "P", 1)
        bc = fe.DirichletBC(V.sub(1), fe.Constant(0.0), mid_height_nodes(xy)(),
                            method="pointwise")
        n_fixed = len(bc.get_boundary_values())
        sol, _ = solve(dom, P, alpha=1.0)
        n = len(xy)
        uy = sol.compute_vertex_values(dom.mesh)[n:2 * n]
        span = {side: np.ptp(uy[np.isclose(xy[:, 0], x0)])
                for side, x0 in (("left", xy[:, 0].min()), ("right", xy[:, 0].max()))}
        good = n_fixed == 2 and min(span.values()) > 0.5 * max(span.values()) > 0
        ok &= good
        print(f"   {k}: pinned y-dofs {n_fixed}, u_y span left {span['left']:.4f} "
              f"right {span['right']:.4f} µm  {'ok' if good else 'FAIL'}")

    print("2. alpha = 0, volume vs interface formulation")
    g0 = {}
    for k, dom in doms.items():
        gv = grow(dom, P, alpha=0.0, formulation="volume")
        gi = grow(dom, P, alpha=0.0, formulation="interface")
        g0[k] = gv
        d = abs(gv - gi) * 100
        ok &= d < 1e-3
        print(f"   {k}: volume {100*gv:.6f} %  interface {100*gi:.6f} %  "
              f"|diff| {d:.2e} pp")

    print("3. alpha = 0, soft cytoplasm (E_cyt = 0.01 MPa)")
    soft = {1: 100, 2: 0.01, 3: 0.01}
    gs = {k: grow(dom, P, alpha=0.0, young_by_label=soft)
          for k, dom in doms.items()}
    d = abs(gs["hvac"] - gs["fvac"]) * 100
    print(f"   fused {100*gs['hvac']:.6f} %  fragmented {100*gs['fvac']:.6f} %"
          f"  |diff| {d:.2e} pp")

    print("4. alpha = 0, mesh refinement (clscale 0.03)")
    # Mesh a copy, so the committed .msh files are never overwritten.
    tmp = tempfile.mkdtemp()
    for k, g in GEO.items():
        fine_geo = os.path.join(tmp, os.path.basename(g))
        shutil.copy(os.path.join(REPO, g), fine_geo)
        dom = build_mesh(fine_geo, clscale=0.03, force=True)
        gf = grow(dom, P, alpha=0.0)
        print(f"   {k}: clscale 0.05 {100*g0[k]:.6f} %  0.03 {100*gf:.6f} %")
    shutil.rmtree(tmp)

    print("\nPASS" if ok else "\nFAIL")


if __name__ == "__main__":
    main()
