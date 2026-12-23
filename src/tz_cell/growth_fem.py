"""
Realistic-time growth of a root TZ cell (bvpy GBVP), fused vs tubulated.

Manuscript model (round 3, Supplemental Fig. S10). Fluid (Maxwell) cytoplasm, isosmotic
protoplast (turgor P on the wall's inner face), wall-only axial Lockhart
growth, cell in a file (lateral faces u_x = 0, bottom u_y = 0, neighbour cell
on top). See growth_forms.py.

Parts (run in the FEniCS env, bash src/wsl/run_fenics.sh):
    calibrate          elastic inflation of the fused cell at several P:
                       sets eps_y (yield) and phi (extensibility) so that
                       RER(P0) = RER_REF, and the volumetric modulus eps_w
                       used by the hydraulic model -> calibration.json
    constant [names]   growth at constant P0 for 3 h (fused = tubulated is
                       expected by construction: the sanity check)
    pt [names]         growth driven by P(t) from cell_osmo.py (control and
                       75 mM NaCl), 6 h
Outputs in data/out/tz_cell/.
"""

import json
import math
import os
import sys
import time

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(ROOT, "src", "function"))

import fenics as fe                                           # noqa: E402
from bvpy.gbvp import GBVP                                    # noqa: E402
from bvpy.domains import CustomDomainGmsh                     # noqa: E402
from bvpy.boundary_conditions import dirichlet, Boundary      # noqa: E402
from bvpy.utils.pre_processing import HeterogeneousParameter  # noqa: E402
from bvpy.vforms.elasticity import StVenantKirchoffPotential  # noqa: E402

from growth_forms import GrowingCellForm, CellGrowth, WALL, CYTO  # noqa: E402
from tz_geometry import BOX                                   # noqa: E402

fe.set_log_level(fe.LogLevel.ERROR)

MESH_DIR = os.path.join(ROOT, "data", "in", "tz_cell")
OUT_DIR = os.path.join(ROOT, "data", "out", "tz_cell")
CALIB = os.path.join(OUT_DIR, "calibration.json")

# ----------------------------------------------------------- parameters ----
E_WALL = 450.0      # MPa  [verify] primary-wall modulus; gives ~4 % axial
                    #      elastic strain at 0.5 MPa in a 0.2 um wall
E_CYTO = 0.01       # MPa  only resists the strain of one step (Maxwell)
NU = 0.3
P0 = 0.5            # MPa  resting turgor [verify]
Y_TURGOR = 0.3      # MPa  yield turgor (Lockhart) [verify]
RER_REF = 0.15      # h^-1 relative elongation rate at P0 [verify]
TAU_CYTO = 1.0 / 3600.0   # h  cytoplasm relaxation time (~1 s)
DT = 2.0 / 60.0     # h    time step
DT_PT = 4.0 / 60.0  # h    time step of the P(t) runs (<= 1 % growth/step)
T_SALT = 1.0        # h    NaCl arrival in cell_osmo.py (Params.t_salt_h)
# Fine steps while turgor falls after NaCl (it passes Y within ~25 s). The
# growth increment is explicit (computed from the state at the start of a
# step), so one coarse step spanning the drop would keep growing at the
# pre-salt rate for the whole step: +0.9 % length with DT_PT.
REFINE_SALT = (T_SALT, T_SALT + 5.0 / 60.0, 10.0 / 3600.0)   # t0, t1, dt (h)
SOLVER = dict(linear_solver="mumps", absolute_tolerance=1e-9,
              relative_tolerance=1e-9)
GEOM = dict(W=BOX.width, L=BOX.length, t=BOX.wall)


def load(name):
    return CustomDomainGmsh(fname=os.path.join(MESH_DIR, f"{name}.msh"))


def make_problem(domain, phi=0.0, eps_y=0.0):
    W, L = BOX.width, BOX.length
    young = HeterogeneousParameter(domain.cdata, {WALL: E_WALL, CYTO: E_CYTO})
    pot = StVenantKirchoffPotential(young=young, poisson=NU)
    vform = GrowingCellForm(potential_energy=pot, F_g=np.identity(3),
                            source=[0., 0., 0.], plane_stress=True,
                            turgor=0.0, geom=GEOM)
    bcs = [dirichlet(0, boundary=Boundary(f"near(x, 0)"), subspace=0),
           dirichlet(0, boundary=Boundary(f"near(x, {W})"), subspace=0),
           dirichlet(0, boundary=Boundary("near(y, 0)"), subspace=1),
           dirichlet(0, boundary=Boundary("all"), subspace=2)]
    growth = CellGrowth(domain.mesh, domain.cdata.array(), phi, eps_y,
                        tau_cyto=TAU_CYTO)
    gb = GBVP(domain=domain, vform=vform, bc=bcs, growth_scheme=growth)
    return gb, vform, growth


class Runner:
    """Steps a GBVP with a time-dependent turgor; retries with dt/2."""

    def __init__(self, gb, vform, growth):
        self.gb, self.vform, self.g = gb, vform, growth
        kin = growth.kin
        xy = kin.xy
        self.top = np.isclose(xy[:, 1], BOX.length)
        self.top_x = xy[self.top, 0]
        self.order = np.argsort(self.top_x)
        lab = growth.labels
        cx = xy[kin.cells].mean(axis=1)
        t = BOX.wall
        self.lateral = ((lab == WALL) & ((cx[:, 0] < t) | (cx[:, 0] > BOX.width - t))
                        & (cx[:, 1] > 0.2 * BOX.length) & (cx[:, 1] < 0.8 * BOX.length))
        self.t = 0.0
        self.P = 0.0

    def _try(self, P, dt):
        sol = self.gb.solution
        saved_u = sol.vector().get_local().copy()
        saved_Fg = self.g.Fg2.copy()
        self.g.dt = dt
        self.vform.turgor.assign(P)
        try:
            self.gb.step(dt, **SOLVER)
            ok = self.inverted() == 0
        except RuntimeError:
            ok = False
        if not ok:
            sol.vector().set_local(saved_u)
            sol.vector().apply("insert")
            self.g.Fg2 = saved_Fg
            self.vform.F_g = self.g.dg0.to_function(saved_Fg)
        return ok

    def advance(self, P, dt, depth=0):
        """Grow over dt (from the current state), then equilibrate at P."""
        if self._try(P, dt):
            self.t += dt
            self.P = P
            return
        if depth > 6:
            raise RuntimeError(f"step failed at t={self.t:.4f} h, P={P}")
        P_mid = 0.5 * (self.P + P)
        self.advance(P_mid, dt / 2, depth + 1)
        self.advance(P, dt / 2, depth + 1)

    def ramp(self, P, n=16):
        """Elastic inflation (no growth: dt = 0) from the current P to P."""
        P_start = self.P
        for k in range(1, n + 1):
            p = P_start + (P - P_start) * k / n
            if not self._try(p, 0.0):
                raise RuntimeError(f"ramp failed at P={p}")
            self.P = p

    def inverted(self):
        F = self.g.kin.F(self.gb.solution)
        return int((np.linalg.det(F) <= 0).sum())

    def metrics(self):
        kin, g = self.g.kin, self.g
        u = kin.displacement(self.gb.solution)
        ux, uy = self.top_x[self.order], u[self.top, 1][self.order]
        L = BOX.length + float(np.trapz(uy, ux) / (ux[-1] - ux[0]))
        outer_area = float(np.trapz(BOX.length + uy, ux))
        F, Fe, Ce, Ee = g.elastic_strain(self.gb.solution)
        area = kin.area0 * np.linalg.det(F)
        wall_area = float(area[g.wall].sum())
        cyto_area = float(area[g.cyto].sum())
        proto = outer_area - wall_area
        Fg = g.Fg2
        return dict(t_h=self.t, P_MPa=self.P, length_um=L,
                    protoplast_area=proto, cyto_area=cyto_area,
                    vac_area=proto - cyto_area,
                    Eyy_lateral=float(Ee[self.lateral, 1, 1].mean()),
                    growth_yy_lateral=float(Fg[self.lateral, 1, 1].mean()),
                    cyto_elastic_max=float(np.abs(Ee[g.cyto]).max()),
                    inverted=self.inverted())


# ---------------------------------------------------------------- parts ----
def part_calibrate():
    gb, vf, g = make_problem(load("fused"))
    r = Runner(gb, vf, g)
    rows = []
    for P in [0.1, 0.2, 0.3, 0.4, 0.5, 0.6]:
        r.ramp(P, n=8)
        rows.append(r.metrics())
        print(f"calib P={P:.2f}  Eyy_lat={rows[-1]['Eyy_lateral']:.5f}  "
              f"L={rows[-1]['length_um']:.4f}", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(OUT_DIR, "growth_calibration.csv"), index=False)
    E_P0 = float(np.interp(P0, d.P_MPa, d.Eyy_lateral))
    E_Y = float(np.interp(Y_TURGOR, d.P_MPa, d.Eyy_lateral))
    phi = RER_REF / (E_P0 - E_Y)
    # volumetric (here: length) elastic modulus, MPa: dP / d ln L at P0
    lnL = np.log(d.length_um)
    eps_w = float(np.polyfit(lnL, d.P_MPa, 1)[0])
    cal = dict(E_wall=E_WALL, E_cyto=E_CYTO, nu=NU, P0=P0, Y=Y_TURGOR,
               RER_ref=RER_REF, eps_y=E_Y, Eyy_P0=E_P0, phi=phi, eps_w=eps_w,
               L0=BOX.length, note="phi in 1/(strain h); eps_w = dP/dlnL")
    with open(CALIB, "w") as f:
        json.dump(cal, f, indent=2)
    print(json.dumps(cal, indent=2))
    return cal


def time_grid(t_end, dt, refine=None):
    """Step end times: every dt, except every dt_fine within (t0, t1] when
    refine = (t0, t1, dt_fine)."""
    t = np.arange(1, int(round(t_end / dt)) + 1) * dt
    if refine:
        t0, t1, dtf = refine
        t = t[(t <= t0 + 1e-9) | (t > t1 + 1e-9)]
        fine = t0 + np.arange(1, int(round((t1 - t0) / dtf)) + 1) * dtf
        t = np.unique(np.round(np.concatenate([t, fine]), 10))
    return t


def run_series(name, P_of_t, t_end, label, dt=DT, save_fields=(), refine=None):
    cal = json.load(open(CALIB))
    gb, vf, g = make_problem(load(name), cal["phi"], cal["eps_y"])
    r = Runner(gb, vf, g)
    t0 = time.time()
    r.ramp(P_of_t(0.0), n=16)
    rows = [r.metrics()]
    grid = time_grid(t_end, dt, refine)
    n_steps = len(grid)
    fields = {}
    for k, t_next in enumerate(grid, start=1):
        r.advance(P_of_t(t_next), t_next - r.t)
        m = r.metrics()
        rows.append(m)
        if any(abs(t_next - ts) < 1e-9 for ts in save_fields):
            F = g.kin.F(gb.solution)
            fields[f"t{t_next:.2f}"] = dict(
                u=g.kin.displacement(gb.solution), gyy=g.Fg2[:, 1, 1].copy(),
                detF=np.linalg.det(F))
        if k % 15 == 0 or k == n_steps:
            print(f"  {name} {label} t={m['t_h']:.2f} h  P={m['P_MPa']:.3f}  "
                  f"L={m['length_um']:.3f}  cyto_el={m['cyto_elastic_max']:.1e}  "
                  f"inv={m['inverted']}  [{time.time() - t0:.0f} s]", flush=True)
    d = pd.DataFrame(rows)
    d["name"], d["series"] = name, label
    d["RER_h"] = np.gradient(np.log(d.length_um), d.t_h)
    if fields:
        np.savez_compressed(
            os.path.join(OUT_DIR, f"growth_fields_{name}_{label}.npz"),
            xy=g.kin.xy, cells=g.kin.cells, labels=g.labels,
            **{f"{k}_{q}": v for k, f in fields.items() for q, v in f.items()})
    return d


def part_constant(names):
    """One CSV per geometry, so geometries can run as parallel processes."""
    for name in names:
        d = run_series(name, lambda t: P0, 3.0, "constant",
                       save_fields=(1.0, 3.0))
        out = os.path.join(OUT_DIR, f"growth_fem_constant_{name}.csv")
        d.to_csv(out, index=False)
        print("wrote", out, flush=True)


def part_pt(names, series=("control", "salt")):
    """P(t) from cell_osmo (data/out/tz_cell/cell_osmo_timecourse.csv)."""
    tc = pd.read_csv(os.path.join(OUT_DIR, "cell_osmo_timecourse.csv"))
    for name in names:
        for ser in series:
            s = tc[(tc.geometry == name) & (tc.scenario == ser)]
            if s.empty:
                print(f"no P(t) for {name} {ser}", flush=True)
                continue
            th, P = s.t_h.values, s.P_MPa.values
            d = run_series(name, lambda t: float(np.interp(t, th, P)),
                           float(th[-1]), ser, dt=DT_PT,
                           save_fields=(1.0, 6.0),
                           refine=REFINE_SALT if ser == "salt" else None)
            out = os.path.join(OUT_DIR, f"growth_fem_pt_{name}_{ser}.csv")
            d.to_csv(out, index=False)
            print("wrote", out, flush=True)


if __name__ == "__main__":
    os.makedirs(OUT_DIR, exist_ok=True)
    part = sys.argv[1]
    names = sys.argv[2:] or ["fused", "tubulated_11", "tubulated_12",
                             "tubulated_13", "tubulated_14", "tubulated_15"]
    if part == "calibrate":
        part_calibrate()
    elif part == "constant":
        part_constant(names)
    elif part == "pt":
        part_pt(names)
    elif part in ("pt_control", "pt_salt"):
        part_pt(names, series=(part[3:],))
    else:
        raise SystemExit(f"unknown part {part}")
