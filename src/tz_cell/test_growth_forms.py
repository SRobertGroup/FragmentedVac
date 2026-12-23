"""
Checks of the growth FEM pieces of the TZ-cell model.

1. GrowingCellForm with dead loads, no neighbour traction and F_g = I gives
   the same solution as the round-2 alpha = 0 model (run_model.solve with
   PressurisedCytoplasmForm) on the original 6.4 um cell, with the same BCs.
2. The follower form differs from the dead-load form only at O(strain).
3. CellGrowth: one Maxwell step removes the cytoplasm's elastic strain
   (U_e -> I) and a wall step adds exactly phi dt (E_yy - eps_y) axially.

Run: bash src/wsl/run_fenics.sh src/tz_cell/test_growth_forms.py
"""

import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src", "function"))

import fenics as fe                                           # noqa: E402
from bvpy import BVP                                          # noqa: E402
from bvpy.boundary_conditions import NormalNeumann, dirichlet, Boundary  # noqa
from bvpy.utils.pre_processing import HeterogeneousParameter  # noqa: E402
from bvpy.vforms.elasticity import StVenantKirchoffPotential  # noqa: E402

from run_model import (build_mesh, solve, mid_height_nodes,    # noqa: E402
                       YOUNG_BY_LABEL, POISSON)
from growth_forms import GrowingCellForm, CellGrowth          # noqa: E402

fe.set_log_level(fe.LogLevel.ERROR)
P = 0.03
SOLVER = dict(linear_solver="mumps", absolute_tolerance=1e-10,
              relative_tolerance=1e-10)


def bcs_like_run_model(mesh):
    c = mesh.coordinates()
    xmin, xmax = c[:, 0].min(), c[:, 0].max()
    left, right = Boundary(f"near(x, {xmin})"), Boundary(f"near(x, {xmax})")
    return [dirichlet(0, boundary=right, subspace=0),
            dirichlet(0, boundary=right, subspace=2),
            dirichlet(0, boundary=left, subspace=0),
            dirichlet(0, boundary=left, subspace=2),
            dirichlet(0, boundary=mid_height_nodes(c), subspace=1,
                      method="pointwise")]


def growing_solution(domain, follower):
    young = HeterogeneousParameter(domain.cdata, YOUNG_BY_LABEL)
    pot = StVenantKirchoffPotential(young=young, poisson=POISSON)
    vf = GrowingCellForm(potential_energy=pot, F_g=np.identity(3),
                         source=[0., 0., 0.], plane_stress=True, turgor=P,
                         follower=follower, neighbour=False)
    pb = BVP(domain=domain, vform=vf, bc=bcs_like_run_model(domain.mesh))
    pb.solve(**SOLVER)
    return pb.solution


def main():
    geo = os.path.join(ROOT, "data", "in", "single_cell_hvac.geo")
    res = []
    domain = build_mesh(geo)
    ref, _ = solve(domain, P, alpha=0.0)
    ur = ref.vector().get_local()
    dead = growing_solution(build_mesh(geo), follower=False).vector().get_local()
    err = np.abs(dead - ur).max() / np.abs(ur).max()
    res.append(("dead-load form = round-2 alpha=0 (rel. max diff)", err, 1e-6))
    fol = growing_solution(build_mesh(geo), follower=True).vector().get_local()
    d = np.abs(fol - ur).max() / np.abs(ur).max()
    res.append(("follower vs dead load (rel. max diff, O(strain))", d, 5e-2))

    # CellGrowth on the same mesh with the reference solution
    dom = build_mesh(geo)
    lab = dom.cdata.array()
    g = CellGrowth(dom.mesh, np.where(lab == 3, 2, lab), phi=2.0, eps_y=0.0)
    g.prev_solution = ref
    g.dt = 0.1
    g.get_growth_increment()
    Fg_new = (np.eye(2) + g.last_G) @ g.Fg2
    F = g.kin.F(ref)
    Fe = F @ np.linalg.inv(Fg_new)
    Ce = np.swapaxes(Fe, -1, -2) @ Fe
    cyto = g.cyto
    res.append(("Maxwell step: cytoplasm |C_e - I| after relaxation",
                float(np.abs(Ce[cyto] - np.eye(2)).max()), 1e-10))
    _, _, _, Ee = g.elastic_strain(ref)
    want = 2.0 * 0.1 * np.clip(Ee[g.wall, 1, 1], 0, None)
    res.append(("wall step: G_yy = phi dt (E_yy - eps_y)_+",
                float(np.abs(g.last_G[g.wall, 1, 1] - want).max()), 1e-12))
    res.append(("wall step: no transverse growth",
                float(np.abs(g.last_G[g.wall][:, [0, 0, 1], [0, 1, 0]]).max()),
                1e-15))
    ok = True
    for name, v, tol in res:
        flag = v <= tol
        ok &= flag
        print(f"{'PASS' if flag else 'FAIL'}  {name}: {v:.3e} (tol {tol:g})")
    print("ALL PASS" if ok else "SOME FAILED")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
