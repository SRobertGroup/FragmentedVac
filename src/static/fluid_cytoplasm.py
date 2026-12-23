"""
Round-2 revision: what if the cytoplasm cannot bear shear (a fluid), or cannot
change volume (incompressible)?  All runs at alpha = 0 (isosmotic protoplast:
no hydrostatic difference across the tonoplast; turgor reaches the wall through
the whole protoplast).

Cytoplasm models (wall E = 100 MPa throughout, corners as the cytoplasm
reference E_REF, as in pressure_partition.py softcyto):

  elastic        : St Venant-Kirchhoff, E = 0.1 MPa, nu = 0.3, plane stress,
                   P1 (the published discretisation).
  fluid          : a fluid at rest carries only its hydrostatic pressure, so the
                   static limit of a viscous cytoplasm of any viscosity is a
                   cytoplasm with no shear stiffness. Modelled as E = 1e-4 MPa
                   (1e-6 of the wall), P1.
  incompressible : in-plane area-conserving neo-Hookean cytoplasm (see
                   vforms.IncompressibleCytoplasmForm), mu = E_REF / 3 (the
                   shear modulus of an incompressible solid with E = 0.1 MPa),
                   kappa = 100 mu and 1000 mu, P2 displacements.

Viscosity itself does not enter: viscous stress ~ mu_visc * strain rate
~ (1-10 Pa s) * 1e-5 /s ~ 1e-4 Pa, against a turgor of ~1e5 Pa.

Parts:
  curves         : elastic and fluid, fused and vti11-like, P = 0.0075-0.08
                   -> data/out/csv/fluid_cytoplasm_curves.csv  (Fig. 4l)
  incompressible : P2 runs at four pressures (incl. P2 elastic/fluid checks)
                   -> data/out/csv/fluid_cytoplasm_incompressible.csv
  fields         : elastic, P = 0.075, vti11-like / fused / irregular (jitter_3)
                   -> data/out/fields/fig4k_<cell>.npz            (Fig. 4k)

Usage:  bash src/wsl/run_fenics.sh src/static/fluid_cytoplasm.py [part ...]
"""

import os
import sys
import numpy as np
import pandas as pd
import fenics as fe

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "function"))

from run_model import build_mesh, solve, solve_ramp, count_inverted
from growth_metrics import relative_growth

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
CSV = os.path.join(REPO, "data/out/csv")
FIELDS = os.path.join(REPO, "data/out/fields")
STUDY = os.path.join(REPO, "data/in/study")

E_REF = 0.1          # MPa, cytoplasm (and corners) for the elastic case
E_FLUID = 1e-4       # MPa, cytoplasm with no meaningful shear stiffness
PRESSURES = [round((i + 3) * 0.0025, 6) for i in range(30)]   # 0.0075 -> 0.08
P_REF = 0.075
P_SUB = [0.0075, 0.03, 0.05, 0.075]

MODELS = {
    "elastic": dict(young_by_label={1: 100, 2: E_REF, 3: E_REF}),
    "fluid": dict(young_by_label={1: 100, 2: E_FLUID, 3: E_REF}),
}
MU = E_REF / 3
INCOMP = {
    f"incompressible_k{r}": dict(young_by_label={1: 100, 2: 1e-6, 3: E_REF},
                                 incompressible=dict(mu=MU, kappa=r * MU),
                                 degree=2)
    for r in (100, 1000)
}


def _domains():
    return {"hvac": build_mesh(os.path.join(REPO, "data/in/single_cell_hvac.geo")),
            "fvac": build_mesh(os.path.join(REPO, "data/in/single_cell_fvac.geo"))}


def _solve(dom, p, previous, **kw):
    """Warm start from the previous pressure, then fall back to ramps.

    A solution with folded (inverted) elements is rejected and retried by
    continuation; if every attempt folds, the last one is returned and tagged.
    """
    steps = (16, 48, 128) if kw.get("incompressible") else (16, 48)
    attempts = [("warm" if previous is not None else "cold",
                 lambda: solve(dom, p, initial_guess=previous, alpha=0.0, **kw))]
    attempts += [(f"ramp{n}", lambda n=n: solve_ramp(dom, p, steps=n, alpha=0.0, **kw))
                 for n in steps]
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


def cyto_area_ratio(sol, cdata, label=2):
    """Deformed / reference in-plane area of the cytoplasm."""
    mesh = sol.function_space().mesh()
    dx = fe.Measure("dx", domain=mesh, subdomain_data=cdata)
    F = fe.Identity(3) + fe.grad(sol)
    J2 = F[0, 0] * F[1, 1] - F[0, 1] * F[1, 0]
    return fe.assemble(J2 * dx(label)) / fe.assemble(fe.Constant(1.0) * dx(label))


def _write(rows, name):
    out = os.path.join(CSV, name)
    pd.DataFrame(rows).to_csv(out, index=False)
    return out


def part_curves():
    doms = _domains()
    rows = []
    for model, kw in MODELS.items():
        for tag, dom in doms.items():
            previous = None
            for p in PRESSURES:
                sol, how = _solve(dom, p, previous, **kw)
                if sol is None:
                    print(f"  {model} {tag} P={p:.4f}: no convergence", flush=True)
                    previous = None
                    continue
                previous = sol
                g = relative_growth(sol)
                rows.append(dict(model=model, config=tag, alpha=0.0, P=p,
                                 rel_growth=g, solver=how))
                print(f"  {model} {tag} P={p:.4f} -> {100*g:.4f} % [{how}]", flush=True)
            _write(rows, "fluid_cytoplasm_curves.csv")
    print(f"wrote {_write(rows, 'fluid_cytoplasm_curves.csv')}")


def part_incompressible():
    doms = _domains()
    runs = {"elastic_P2": dict(MODELS["elastic"], degree=2),
            "fluid_P2": dict(MODELS["fluid"], degree=2)}
    runs.update(INCOMP)
    rows = []
    for model, kw in runs.items():
        for tag, dom in doms.items():
            previous = None
            for p in P_SUB:
                sol, how = _solve(dom, p, previous, **kw)
                if sol is None:
                    print(f"  {model} {tag} P={p}: no convergence", flush=True)
                    previous = None
                    continue
                previous = sol
                g = relative_growth(sol)
                a = cyto_area_ratio(sol, dom.cdata)
                rows.append(dict(model=model, config=tag, alpha=0.0, P=p,
                                 rel_growth=g, cyto_area_ratio=a, solver=how))
                print(f"  {model} {tag} P={p} -> {100*g:.4f} %  "
                      f"cyto area x{a:.5f} [{how}]", flush=True)
            _write(rows, "fluid_cytoplasm_incompressible.csv")
    print(f"wrote {_write(rows, 'fluid_cytoplasm_incompressible.csv')}")


def strain_fields(sol, cdata):
    """Vertex displacements and per-cell Green-Lagrange strain magnitude.

    Strain magnitude is the Frobenius norm of the in-plane Green-Lagrange
    strain E = (F^T F - I)/2, constant per cell for P1 (DG0 projection).
    """
    mesh = sol.function_space().mesh()
    F = fe.Identity(3) + fe.grad(sol)
    F2 = fe.as_matrix([[F[0, 0], F[0, 1]], [F[1, 0], F[1, 1]]])
    E = 0.5 * (F2.T * F2 - fe.Identity(2))
    V0 = fe.FunctionSpace(mesh, "DG", 0)
    mag = fe.project(fe.sqrt(fe.inner(E, E)), V0)
    dofmap = V0.dofmap()
    cellmag = np.array([mag.vector()[dofmap.cell_dofs(c)[0]]
                        for c in range(mesh.num_cells())])
    nv = mesh.num_vertices()
    vals = sol.compute_vertex_values(mesh)
    disp = np.column_stack([vals[0:nv], vals[nv:2 * nv]])
    labels = cdata.array().copy()
    return dict(xy=mesh.coordinates()[:, :2].copy(), cells=mesh.cells().copy(),
                disp=disp, strain=cellmag, label=labels)


def _cell_jacobian(f):
    """Deformed / reference area of each triangle (in-plane)."""
    def area(P):
        a, b, c = (P[f["cells"][:, k]] for k in range(3))
        return 0.5 * ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1])
                      - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))
    return area(f["xy"] + f["disp"]) / area(f["xy"])


def part_fields():
    from lib_fun import CustomDomainGmsh
    os.makedirs(FIELDS, exist_ok=True)
    doms = _domains()
    cells = {"fragmented": doms["fvac"], "fused": doms["hvac"],
             "irregular": CustomDomainGmsh(fname=os.path.join(STUDY, "jitter_N9_3.msh"))}
    for name, dom in cells.items():
        # Always by continuation: a cold Newton solve at full load can land on a
        # spurious folded equilibrium of the St Venant-Kirchhoff cytoplasm
        # (seen for the vti11-like cell: 9 inverted elements at a tonoplast).
        sol, _ = solve_ramp(dom, P_REF, steps=30, alpha=0.0, **MODELS["elastic"])
        how = "ramp30"
        f = strain_fields(sol, dom.cdata)
        n_inv = int((_cell_jacobian(f) <= 0).sum())
        g = relative_growth(sol)
        out = os.path.join(FIELDS, f"fig4k_{name}.npz")
        np.savez_compressed(out, rel_growth=g, P=P_REF, E_cyt=E_REF, alpha=0.0, **f)
        print(f"  {name}: {100*g:.4f} %, strain max {f['strain'].max():.3f}, "
              f"inverted elements {n_inv} [{how}] -> {out}", flush=True)


if __name__ == "__main__":
    parts = sys.argv[1:] or ["curves", "incompressible", "fields"]
    for part in parts:
        print(f"=== {part} ===", flush=True)
        globals()[f"part_{part}"]()
