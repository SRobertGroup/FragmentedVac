"""
Single root cell: coupled water, osmotic and Na+ transport with growth.

Manuscript model (round 3, Supplemental Figs S9-S11). Extends
the round-2 three-node model (src/function/toy_hydraulics.py, unchanged)
from a 10-minute water balance to hours, with solutes and wall growth, for a
fused vs a tubulated vacuole of the same volume. Built on openalea.mecha: conductivities from the
MECHA Hydraulics.xml, the wall + membrane series conductance of MECHA's
_fill_membrane, van 't Hoff with MECHA's R, the HydraulicTonoplast edge of
toy_hydraulics, and the apoplastic NaCl arrival from apoplast_nacl.py.

Compartments: apoplast (A, Dirichlet), cytosol (C), vacuole (V).
Protoplast: a cylinder of radius a = W_in / 2 (the FEM cell), length L(t);
it elongates only (lateral walls held by neighbouring files).

Water (Kedem-Katchalsky, flows in um^3 s^-1, potentials in MPa):
    J_m = K_m [(P_A - P_C) - (pi_A - pi_C)_sigma]      apoplast -> cytosol
    J_t = K_t [(P_C - P_V) - (pi_C - pi_V)]            cytosol -> vacuole
    dV/dt = J_m (V = V_C + V_V = pi a^2 L),  dV_V/dt = J_t
Wall (Ortega, augmented Lockhart), sharing the FEM growth law:
    dP_C/dt = eps_w (J_m / V - phi_v (P_C - Y)_+)
Tonoplast: P_V = P_C + c_L gamma A_t / V_V (Laplace; c_L = 2/3 for spheres,
    1/2 for cylinders, 0.6 used), gamma = gamma_0 + K_A (A_t / A_ref - 1)_+,
    A_ref relaxes to A_t with tau_mem (membrane supply during growth).
Na+ (mol s^-1):
    plasma membrane influx: Goldman-Hodgkin-Katz at V_m = -120 mV
        (almost independent of cytosolic Na+ at this potential)
    SOS1 efflux:  f_pm A_pm V_sos c_C / (K_sos + c_C)
    SOS1 into the vacuole (1 - f_pm, tonoplast/prevacuoles; Ramakrishna
        et al. 2025): scales with A_t like NHX. Reference f_pm = 1.
    NHX into the vacuole:  A_t V_nhx c_C / (K_nhx + c_C)   <- tonoplast area
    tonoplast leak (cytosol -> vacuole): P_tl A_t (c_C - c_V)
Background osmolytes: imported in proportion to wall growth, so their
    concentrations stay constant during steady growth; no import when growth
    stops (no osmotic adjustment other than Na+, unless k_adj > 0).

Geometry of the vacuole (from data/out/tz_cell/geometry_summary.csv):
    A_t = kappa (P_2D / A_2D) V_V, kappa = 1.75 [3D/2D shape factor; 1.5 for
    discs -> spheres, 2 for strips -> cylinders]. The tubulated / fused
    tonoplast-area ratio is therefore the 2D perimeter ratio (4.3).

Parameters marked [verify] in PARAMS. Run (MECHA env):
    bash src/wsl/run_mecha.sh src/tz_cell/cell_osmo.py [checks] [main] [sweep] [rer] [load] [sos1loc]
"""

from dataclasses import dataclass, replace, asdict
import json
import math
import os
import sys

import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(ROOT, "src", "function"))
OUT_DIR = os.path.join(ROOT, "data", "out", "tz_cell")

from openalea.mecha.utils.data_loader import HydraulicData        # noqa: E402
from toy_hydraulics import (membrane_series_conductance,          # noqa: E402
                            HydraulicTonoplast, R_HPA, HPA_PER_MPA,
                            S_PER_DAY)

HYDRAULICS = os.path.join(ROOT, "data", "in", "Hydraulics_toy.xml")
F_FARADAY = 96485.0
R_SI = 8.314

# cm^3 hPa^-1 d^-1  ->  um^3 MPa^-1 s^-1
COND_TO_UM3_MPA_S = 1.0e12 * HPA_PER_MPA / S_PER_DAY


@dataclass
class Params:
    # geometry (FEM cell: 15 x 30 um outside, 0.2 um wall)
    radius: float = 7.3                 # um, W_in / 2
    L0: float = 29.6                    # um, protoplast length
    vac_fraction: float = 0.70
    perim_over_area: float = 0.2406     # um^-1, 2D P/A of the vacuole
    kappa: float = 1.75                 # 3D/2D shape factor [assumption]
    c_L: float = 0.6                    # Laplace shape factor
    # hydraulics (MECHA Hydraulics.xml, scenario 0)
    f_t: float = 100.0                  # k_tonoplast / (kmb + kAQP) [verify]
    kaqp_factor: float = 1.0
    wall_half_thickness: float = 0.1    # um
    sigma_nacl: float = 1.0             # PM reflection coefficient [verify]
    # wall (shared with the FEM: growth_fem.py calibration)
    P0: float = 0.5                     # MPa
    Y: float = 0.3                      # MPa
    eps_w: float = 12.16                # MPa, FEM dP/dlnL
    phi_v: float = 0.70                 # h^-1 MPa^-1, = RER / (P0 - Y)
    # tonoplast tension
    gamma0: float = 0.1e-3              # N/m resting [Mogilner & Manhart]
    K_A: float = 0.2                    # N/m area modulus
    tau_mem: float = 1.0 / 60.0         # h, membrane supply (exocytosis) [assumption]
    # Na+ [all verify]
    nacl_mM: float = 75.0
    osm_coeff: float = 0.93
    T: float = 293.15
    Vm: float = -0.120                  # V, plasma membrane potential
    na_load_mM_h: float = 10.0          # initial net loading (c_C = 0), mM/h
    sos1_ratio: float = 0.5             # SOS1 capacity / initial influx
    # share of SOS1 capacity at the plasma membrane (export); the rest sits on
    # tonoplast / prevacuoles and sequesters Na+ into the vacuole, scaling
    # with tonoplast area (Ramakrishna et al. 2025, Nature 637: 1228)
    sos1_pm_frac: float = 1.0
    K_sos: float = 10.0                 # mM
    nhx_ratio: float = 1.0              # NHX capacity (fused) / initial influx
    K_nhx: float = 10.0                 # mM
    tonoplast_leak: float = 1e-3        # P_tl relative to the PM GHK P_Na
    k_adj: float = 0.0                  # h^-1 compatible-solute synthesis gain
    # time
    t_salt_h: float = 1.0
    t_end_h: float = 6.0
    salt: bool = True
    tissue: str = "cortex"              # apoplast_nacl.csv column


def mM(n_mol, V_um3):
    """mol in um^3 -> mM (mol m^-3)."""
    return n_mol / (V_um3 * 1e-18)


class CellOsmo:
    def __init__(self, p: Params, apo=None):
        self.p = p
        hd = HydraulicData(hydraulics_file=HYDRAULICS)
        kw = hd.get_kw_value(0)
        kmb = hd.kmb
        kaqp = hd.get_aquaporin_contributions(0)["kaqp"] * p.kaqp_factor
        self.k_pm = (kw, kmb, kaqp)
        self.kt = p.f_t * (kmb + hd.get_aquaporin_contributions(0)["kaqp"])
        self.RT = R_HPA * p.T / HPA_PER_MPA        # MPa cm^3 / mol
        self.RT_mM = self.RT * 1e-6                # MPa per mM
        self.apo = apo                             # (t_s, c_rel) arrays

        a, L0 = p.radius, p.L0
        self.area_xs = math.pi * a ** 2
        V0 = self.area_xs * L0
        VV0 = p.vac_fraction * V0
        self.V0, self.VV0, self.VC0 = V0, VV0, V0 - VV0
        # GHK factor at Vm: inward flux = P A (nu c_A - nu c_C e^nu)/(e^nu - 1)
        nu = F_FARADAY * p.Vm / (R_SI * p.T)
        self.nu = nu
        self.ghk_in = -nu / (1 - math.exp(nu))             # x c_A
        self.ghk_out = -nu * math.exp(nu) / (1 - math.exp(nu))  # x c_C
        # P_Na (um/s) from the initial net loading rate at c_C = 0
        A_pm0 = self.A_pm(L0)
        load = p.na_load_mM_h / 3600.0 * V0 * 1e-18        # mol/s
        self.P_na = load / (A_pm0 * 1e-12 * self.ghk_in * p.nacl_mM)  # m/s
        sos_pm = p.sos1_ratio * p.sos1_pm_frac
        sos_t = p.sos1_ratio * (1.0 - p.sos1_pm_frac)
        self.sos_V = sos_pm * load / (A_pm0 * 1e-12)          # mol m^-2 s^-1
        At0_fused = p.kappa * 0.2406 * VV0                   # fused reference
        self.nhx_V = p.nhx_ratio * load / (At0_fused * 1e-12)
        self.sos_t_V = sos_t * load / (At0_fused * 1e-12)    # per tonoplast area
        self.P_tl = p.tonoplast_leak * self.P_na

        self.state0 = self._initial()

    # ---------------------------------------------------------- geometry --
    def A_pm(self, L):
        a = self.p.radius
        return 2 * math.pi * a * L + 2 * math.pi * a ** 2

    def A_t(self, VV):
        return self.p.kappa * self.p.perim_over_area * VV

    def K_m(self, L):
        kw, kmb, kaqp = self.k_pm
        return membrane_series_conductance(
            kw, kmb, kaqp, self.p.wall_half_thickness,
            self.A_pm(L)) * COND_TO_UM3_MPA_S

    def K_t(self, VV):
        return self.kt * self.A_t(VV) * 1e-8 * COND_TO_UM3_MPA_S

    def tonoplast(self, VV):
        """MECHA-style descriptor of the tonoplast edge at volume VV."""
        return HydraulicTonoplast(cytosol=None, vacuole=None,
                                  area=self.A_t(VV), kt=self.kt)

    # ------------------------------------------------------------ inputs --
    def c_apo(self, t_h):
        p = self.p
        if not p.salt or t_h < p.t_salt_h:
            return 0.0
        if self.apo is None:
            return p.nacl_mM
        ts = (t_h - p.t_salt_h) * 3600.0
        return p.nacl_mM * float(np.interp(ts, self.apo[0], self.apo[1],
                                           right=self.apo[1][-1]))

    def g_wall(self, P):
        return self.p.phi_v * max(P - self.p.Y, 0.0)       # h^-1

    def laplace(self, VV, Aref):
        p = self.p
        At = self.A_t(VV)
        gamma = p.gamma0 + p.K_A * max(At / Aref - 1.0, 0.0)
        return p.c_L * gamma * At / VV * 1e6 / 1e6, gamma   # N/m * um^-1 -> MPa
        # gamma [N/m] * (A/V) [um^-1] = N/m * 1e6 m^-1 = Pa ; /1e6 -> MPa

    # ------------------------------------------------------------- state --
    # y = [L, VV, P_C, nNaC, nNaV, nOsC, nOsV, Aref, W_in, Na_in]
    # (W_in, Na_in: running integrals of the PM fluxes, for balance checks)
    def _initial(self):
        """Steady growth at P0 with no salt: background osmolyte
        concentrations make water flow exactly feed the growth."""
        p = self.p
        L0, VV0, VC0 = p.L0, self.VV0, self.VC0
        g = self.g_wall(p.P0) / 3600.0                     # s^-1
        Jm = g * self.V0
        Jt = g * VV0
        piC = p.P0 + Jm / self.K_m(L0)                     # P_A = pi_A = 0
        At0 = self.A_t(VV0)
        Aref0 = At0 / (1.0 + p.gamma0 / p.K_A) if p.K_A > 0 else At0
        dPt, _ = self.laplace(VV0, Aref0)
        PV = p.P0 + dPt
        # psi_C - psi_V = Jt / K_t ->  piV = PV - (P0 - piC) + Jt/K_t
        piV = PV - (p.P0 - piC) + Jt / self.K_t(VV0)
        nOsC = piC / self.RT_mM * VC0 * 1e-18
        nOsV = piV / self.RT_mM * VV0 * 1e-18
        return np.array([L0, VV0, p.P0, 0.0, 0.0, nOsC, nOsV, Aref0, 0.0, 0.0])

    def fluxes(self, t_h, y):
        p = self.p
        L, VV, PC, nNaC, nNaV, nOsC, nOsV, Aref = y[:8]
        V = self.area_xs * L
        VC = V - VV
        cNaC, cNaV = mM(nNaC, VC), mM(nNaV, VV)
        cOsC, cOsV = mM(nOsC, VC), mM(nOsV, VV)
        cA = self.c_apo(t_h)
        nacl = 2 * p.osm_coeff
        piA = self.RT_mM * nacl * cA * p.sigma_nacl
        piC = self.RT_mM * (cOsC + nacl * cNaC)
        piC_s = self.RT_mM * (cOsC + nacl * cNaC * p.sigma_nacl)
        piV = self.RT_mM * (cOsV + nacl * cNaV)
        dPt, gamma = self.laplace(VV, Aref)
        PV = PC + dPt
        Jm = self.K_m(L) * ((0.0 - PC) - (piA - piC_s))        # um^3/s
        Jt = self.K_t(VV) * ((PC - PV) - (piC - piV))
        A_pm = self.A_pm(L) * 1e-12                              # m^2
        At = self.A_t(VV) * 1e-12
        J_in = self.P_na * A_pm * (self.ghk_in * cA - self.ghk_out * cNaC)
        J_sos = A_pm * self.sos_V * cNaC / (p.K_sos + cNaC)
        J_nhx = At * self.nhx_V * cNaC / (p.K_nhx + cNaC)
        J_sos_t = At * self.sos_t_V * cNaC / (p.K_sos + cNaC)    # into vacuole
        # passive, cytosol -> vacuole like the other tonoplast fluxes, so it
        # runs down the gradient (before 18 Dec 2026 the sign was reversed)
        J_leak = self.P_tl * At * (cNaC - cNaV)
        g = self.g_wall(PC)                                      # h^-1
        return dict(V=V, VC=VC, cNaC=cNaC, cNaV=cNaV, cOsC=cOsC, cOsV=cOsV,
                    cA=cA, piC=piC, piV=piV, PV=PV, dPt=dPt, gamma=gamma,
                    Jm=Jm, Jt=Jt, J_in=J_in, J_sos=J_sos, J_nhx=J_nhx,
                    J_sos_t=J_sos_t, J_leak=J_leak, g=g, At=self.A_t(VV))

    def rhs(self, t_h, y):
        p = self.p
        L, VV, PC, nNaC, nNaV, nOsC, nOsV, Aref = y[:8]
        f = self.fluxes(t_h, y)
        s = 3600.0
        dV = f["Jm"] * s                                       # um^3/h
        dL = dV / self.area_xs
        dVV = f["Jt"] * s
        dPC = p.eps_w * (f["Jm"] * s / f["V"] - f["g"])
        if PC <= 0 and dPC < 0:
            dPC = 0.0
        dNaC = (f["J_in"] - f["J_sos"] - f["J_nhx"] - f["J_sos_t"]
                - f["J_leak"]) * s
        dNaV = (f["J_nhx"] + f["J_sos_t"] + f["J_leak"]) * s
        # background osmolytes: imported with wall growth (constant
        # concentration in steady growth), plus optional adjustment
        cC0 = self._c0[0]
        cV0 = self._c0[1]
        dOsC = cC0 * 1e-18 * f["VC"] * f["g"]
        dOsV = cV0 * 1e-18 * VV * f["g"]
        if p.k_adj > 0:
            dOsC += p.k_adj * max(p.P0 - PC, 0.0) / self.RT_mM * f["VC"] * 1e-18
        dAref = (f["At"] - Aref) / p.tau_mem if f["At"] > Aref else 0.0
        return [dL, dVV, dPC, dNaC, dNaV, dOsC, dOsV, dAref, dV,
                (f["J_in"] - f["J_sos"]) * s]

    def run(self, n_out=721):
        p = self.p
        y0 = self.state0
        self._c0 = (mM(y0[5], self.VC0), mM(y0[6], self.VV0))
        t_eval = np.linspace(0, p.t_end_h, n_out)
        pieces = [(0.0, p.t_salt_h), (p.t_salt_h, p.t_end_h)] if p.salt \
            else [(0.0, p.t_end_h)]
        ts, ys = [], []
        y = y0
        for a, b in pieces:
            te = t_eval[(t_eval >= a) & (t_eval <= b)]
            sol = solve_ivp(self.rhs, (a, b), y, method="BDF", t_eval=te,
                            rtol=1e-8, atol=1e-14, max_step=0.02,
                            first_step=1e-7)
            if not sol.success:
                raise RuntimeError(sol.message)
            keep = slice(1, None) if ts else slice(None)
            ts.append(sol.t[keep]); ys.append(sol.y[:, keep])
            y = sol.y[:, -1]
        T = np.concatenate(ts)
        Y = np.concatenate(ys, axis=1)
        rows = []
        for t, y in zip(T, Y.T):
            f = self.fluxes(t, y)
            rows.append(dict(t_h=t, L_um=y[0], V_um3=f["V"], VC_um3=f["VC"],
                             VV_um3=y[1], P_MPa=y[2], PV_MPa=f["PV"],
                             dPt_MPa=f["dPt"],
                             alpha=f["dPt"] / f["PV"] if f["PV"] > 0 else np.nan,
                             c_apo_mM=f["cA"], cNaC_mM=f["cNaC"],
                             cNaV_mM=f["cNaV"], cOsC_mM=f["cOsC"],
                             cOsV_mM=f["cOsV"], piC_MPa=f["piC"],
                             piV_MPa=f["piV"], growth_h=f["g"],
                             Na_cell_mol=y[3] + y[4], J_in=f["J_in"],
                             J_sos=f["J_sos"], J_nhx=f["J_nhx"],
                             J_sos_t=f["J_sos_t"],
                             W_in_um3=y[8], Na_in_mol=y[9],
                             Jm_um3_s=f["Jm"], Jt_um3_s=f["Jt"],
                             At_um2=f["At"], gamma_mN=f["gamma"] * 1e3))
        return pd.DataFrame(rows)


# ------------------------------------------------------------------ setup --
def load_inputs():
    geo = pd.read_csv(os.path.join(OUT_DIR, "geometry_summary.csv"))
    apo = pd.read_csv(os.path.join(OUT_DIR, "apoplast_nacl.csv"))
    cal = json.load(open(os.path.join(OUT_DIR, "calibration.json")))
    # FEM relative elongation rate of the whole cell at P0, measured at the
    # start of growth (calibration.json "RER_fem"; all reported runs use it).
    # The FEM rate then rises slowly as the transverse walls (which do not
    # grow) become a smaller share of the cell: median 0.1426 h^-1 over 3 h.
    rer = cal.get("RER_fem", cal["RER_ref"])
    base = Params(P0=cal["P0"], Y=cal["Y"], eps_w=cal["eps_w"],
                  phi_v=rer / (cal["P0"] - cal["Y"]))
    return geo, apo, base, rer


def params_for(base, geo_row, **kw):
    return replace(base, perim_over_area=float(geo_row.tonoplast_perimeter
                                               / geo_row.vac_area), **kw)


def summarise(d, p, name):
    pre = d[d.t_h <= p.t_salt_h + 1e-9]
    post = d[d.t_h > p.t_salt_h]
    Pmin = float(post.P_MPa.min()) if len(post) else np.nan
    above = post[(post.t_h > post.t_h.iloc[int(post.P_MPa.values.argmin())])
                 & (post.P_MPa >= p.Y)] if len(post) else post
    t_rec = float(above.t_h.iloc[0] - p.t_salt_h) if len(above) else np.nan
    return dict(geometry=name, P_min=Pmin, t_recover_Y_h=t_rec,
                P_end=float(d.P_MPa.iloc[-1]),
                L_end=float(d.L_um.iloc[-1]),
                growth_end_rel=float(d.L_um.iloc[-1] / d.L_um.iloc[0]),
                cNaC_max=float(d.cNaC_mM.max()),
                cNaC_end=float(d.cNaC_mM.iloc[-1]),
                cNaV_end=float(d.cNaV_mM.iloc[-1]),
                Na_cell_end_mM=float(d.Na_cell_mol.iloc[-1]
                                     / (d.V_um3.iloc[-1] * 1e-18)),
                alpha_max=float(d.alpha.max()),
                gamma_max_mN=float(d.gamma_mN.max()),
                # cytosol and vacuole volume after the step, relative to
                # their value at the step (shrinkage by the salt)
                VC_rel_min=float(post.VC_um3.min() / pre.VC_um3.iloc[-1])
                if len(post) else np.nan,
                VV_rel_min=float(post.VV_um3.min() / pre.VV_um3.iloc[-1])
                if len(post) else np.nan)


# ------------------------------------------------------------------ parts --
def apo_curve(apo, tissue):
    return (apo.t_s.values, apo[tissue].values)


def part_checks():
    geo, apo, base, rer = load_inputs()
    fused = geo[geo.kind == "fused"].iloc[0]
    tub = geo[geo.kind == "tubulated"].iloc[0]
    res = []
    # 1. the initial state is a steady-growth state (rates at t = 0)
    m = CellOsmo(params_for(base, fused, salt=False))
    m._c0 = (mM(m.state0[5], m.VC0), mM(m.state0[6], m.VV0))
    r0 = m.rhs(0.0, m.state0)
    res.append(("t=0: dP/dt (MPa/h)", abs(r0[2]), 1e-9,
                "initial state is stationary"))
    f0 = m.fluxes(0.0, m.state0)
    res.append(("t=0: d ln(c_os,C)/dt (1/h)",
                abs(r0[5] / m.state0[5] - (r0[0] * m.area_xs - r0[1]) / f0["VC"]),
                1e-9, "osmolyte import keeps pace with growth"))
    # 2. no salt, 3 h: slow drift only (surface/volume falls as L grows)
    d = CellOsmo(
        params_for(base, fused, salt=False, t_end_h=3.0)).run(n_out=181)
    res.append(("no salt 3 h: max |P - P0| (MPa)",
                float(np.abs(d.P_MPa - base.P0).max()), 5e-3,
                "physical drift: A_pm/V falls as the cell lengthens"))
    rer_m = float(np.log(d.L_um.iloc[-1] / d.L_um.iloc[0]) / 3.0)
    res.append(("no salt 3 h: |RER - phi_v (P0 - Y)| / RER",
                abs(rer_m / rer - 1), 1e-2, "growth law matches the FEM"))
    # 3. water and Na balance (ODE accumulators), salt run
    d = CellOsmo(params_for(base, fused), apo_curve(apo, base.tissue)).run()
    res.append(("water balance |V - V0 - int J_m| / V0",
                float(np.abs(d.V_um3 - d.V_um3.iloc[0] - d.W_in_um3).max()
                      / d.V_um3.iloc[0]), 1e-6, "solver accuracy"))
    res.append(("Na balance |n_cell - int (J_in - J_sos)| / n_end",
                float(np.abs(d.Na_cell_mol - d.Na_in_mol).max()
                      / d.Na_cell_mol.iloc[-1]), 1e-6, "solver accuracy"))
    # 4. no NHX, no SOS1, tonoplast never limiting: geometry has no effect
    kw = dict(nhx_ratio=0.0, sos1_ratio=0.0, f_t=1e4, K_A=1e-6)
    a = CellOsmo(params_for(base, fused, **kw), apo_curve(apo, base.tissue)).run()
    b = CellOsmo(params_for(base, tub, **kw), apo_curve(apo, base.tissue)).run()
    res.append(("NHX=SOS1=0, f_t=1e4: max |P_fused - P_tub| (MPa)",
                float(np.abs(a.P_MPa - b.P_MPa).max()), 1e-4,
                "only tonoplast area/transport distinguishes the geometries"))
    # 5. same, at the realistic f_t = 100: the hydraulic effect alone
    kw = dict(nhx_ratio=0.0, sos1_ratio=0.0)
    a = CellOsmo(params_for(base, fused, **kw), apo_curve(apo, base.tissue)).run()
    b = CellOsmo(params_for(base, tub, **kw), apo_curve(apo, base.tissue)).run()
    res.append(("NHX=SOS1=0, f_t=100: max |P_fused - P_tub| (MPa)",
                float(np.abs(a.P_MPa - b.P_MPa).max()), np.inf,
                "reported, not tested: water-exchange effect of tonoplast area"))
    out = pd.DataFrame(res, columns=["check", "value", "tolerance", "meaning"])
    out["pass"] = out.value <= out.tolerance
    out.to_csv(os.path.join(OUT_DIR, "cell_osmo_checks.csv"), index=False)
    print(out.to_string(index=False))
    return out


def part_main():
    geo, apo, base, rer = load_inputs()
    frames, summ = [], []
    for _, g in geo.iterrows():
        for scen, salt in (("control", False), ("salt", True)):
            p = params_for(base, g, salt=salt)
            d = CellOsmo(p, apo_curve(apo, p.tissue)).run()
            d["geometry"], d["scenario"] = g["name"], scen
            frames.append(d)
            if salt:
                summ.append(summarise(d, p, g["name"]))
    tc = pd.concat(frames)
    tc.to_csv(os.path.join(OUT_DIR, "cell_osmo_timecourse.csv"), index=False)
    s = pd.DataFrame(summ)
    s.to_csv(os.path.join(OUT_DIR, "cell_osmo_summary.csv"), index=False)
    with open(os.path.join(OUT_DIR, "cell_osmo_params.json"), "w") as f:
        json.dump(dict(asdict(base), RER_used=rer), f, indent=2)
    print(s.round(4).to_string(index=False))


def part_sweep():
    """NHX capacity x SOS1 capacity x tonoplast water conductance."""
    geo, apo, base, rer = load_inputs()
    fused = geo[geo.kind == "fused"].iloc[0]
    tub = geo[geo.name == "tubulated_11"].iloc[0]
    rows = []
    for nhx in [0.0, 0.1, 0.3, 1.0, 3.0, 10.0]:
        for sos in [0.0, 0.25, 0.5, 1.0, 2.0]:
            for f_t in [1.0, 10.0, 100.0]:
                out = {}
                for lab, g in (("fused", fused), ("tub", tub)):
                    p = params_for(base, g, nhx_ratio=nhx, sos1_ratio=sos,
                                   f_t=f_t)
                    d = CellOsmo(p, apo_curve(apo, p.tissue)).run(n_out=361)
                    out[lab] = summarise(d, p, lab)
                rows.append(dict(nhx_ratio=nhx, sos1_ratio=sos, f_t=f_t,
                                 **{f"{k}_{lab}": v for lab in out
                                    for k, v in out[lab].items()
                                    if k != "geometry"}))
                print(f"nhx={nhx:5.1f} sos={sos:4.2f} f_t={f_t:5.0f}  "
                      f"L_end fused={out['fused']['L_end']:.3f} "
                      f"tub={out['tub']['L_end']:.3f}  t_rec "
                      f"{out['fused']['t_recover_Y_h']:.2f}/"
                      f"{out['tub']['t_recover_Y_h']:.2f} h", flush=True)
    d = pd.DataFrame(rows)
    d["dL_rel_pct"] = 100 * (d.L_end_tub / d.L_end_fused - 1)
    d.to_csv(os.path.join(OUT_DIR, "cell_osmo_sweep.csv"), index=False)
    print("wrote sweep")


def part_rer():
    """Sensitivity to the growth rate. Measured: TZ 150-250 um (median 200)
    with 6-8 cells (median 7) -> ~29 um cells; roots grow 3-4 mm per 24 h
    (~146 um/h). 0.14 h^-1 over a 200 um TZ gives ~28 um/h (~20 % of root
    growth, the rest from the elongation zone); 0.7 h^-1 is the upper bound
    if the TZ produced all of it (146 / 200)."""
    geo, apo, base, rer = load_inputs()
    fused = geo[geo.kind == "fused"].iloc[0]
    tub = geo[geo.name == "tubulated_11"].iloc[0]
    rows = []
    for r in [0.07, rer, 0.35, 0.73]:
        out = {}
        for lab, g in (("fused", fused), ("tub", tub)):
            p = params_for(base, g, phi_v=r / (base.P0 - base.Y))
            d = CellOsmo(p, apo_curve(apo, p.tissue)).run(n_out=721)
            out[lab] = summarise(d, p, lab)
        rows.append(dict(RER_h=r, TZ_velocity_um_h=r * 200.0,
                         **{f"{k}_{lab}": v for lab in out
                            for k, v in out[lab].items() if k != "geometry"}))
    d = pd.DataFrame(rows)
    d["dL_rel_pct"] = 100 * (d.L_end_tub / d.L_end_fused - 1)
    d.to_csv(os.path.join(OUT_DIR, "cell_osmo_rer.csv"), index=False)
    print(d[["RER_h", "TZ_velocity_um_h", "t_recover_Y_h_fused",
             "t_recover_Y_h_tub", "growth_end_rel_fused", "growth_end_rel_tub",
             "dL_rel_pct"]].round(3).to_string(index=False))


def part_load():
    """Sensitivity to the Na+ loading rate (it sets the time scale of osmotic
    adjustment; SOS1 and NHX capacities scale with it) and to the
    half-saturation constants (reference 10 mM; measured apparent Km of
    plasma-membrane Na+/H+ exchange 22.8 mM, Qiu et al. 2003; ~42 mM quoted
    for AtNHX1, Venema et al. 2002 [unverified]). The model has no turgor
    regulation: with fast loading, turgor rises above P0 after recovery, so
    the robust measure is the time to regain the yield turgor."""
    geo, apo, base, rer = load_inputs()
    fused = geo[geo.kind == "fused"].iloc[0]
    tub = geo[geo.name == "tubulated_11"].iloc[0]
    rows = []
    for load in [1.0, 3.0, 10.0, 30.0, 100.0]:
        for K_sos, K_nhx in [(10.0, 10.0), (22.8, 42.0)]:
            out = {}
            for lab, g in (("fused", fused), ("tub", tub)):
                p = params_for(base, g, na_load_mM_h=load, K_sos=K_sos,
                               K_nhx=K_nhx)
                d = CellOsmo(p, apo_curve(apo, p.tissue)).run(n_out=721)
                out[lab] = summarise(d, p, lab)
                out[lab]["P_max_after_salt"] = float(
                    d[d.t_h > p.t_salt_h + 0.1].P_MPa.max())
            rows.append(dict(na_load_mM_h=load, K_sos=K_sos, K_nhx=K_nhx,
                             **{f"{k}_{lab}": v for lab in out
                                for k, v in out[lab].items() if k != "geometry"}))
    d = pd.DataFrame(rows)
    d["dL_rel_pct"] = 100 * (d.L_end_tub / d.L_end_fused - 1)
    d["t_recover_ratio"] = d.t_recover_Y_h_tub / d.t_recover_Y_h_fused
    d.to_csv(os.path.join(OUT_DIR, "cell_osmo_load.csv"), index=False)
    print(d[["na_load_mM_h", "K_sos", "K_nhx", "t_recover_Y_h_fused",
             "t_recover_Y_h_tub", "t_recover_ratio", "P_max_after_salt_fused",
             "P_max_after_salt_tub", "dL_rel_pct"]].round(3).to_string(index=False))


def part_sos1loc():
    """Where SOS1 sits. In root meristem/TZ cells most SOS1 is on prevacuoles
    and the tonoplast and drives vacuolar Na+ sequestration rather than export
    (Ramakrishna et al. 2025). The share at the plasma membrane is varied from
    1 (reference: all export) to 0 (all sequestration, scaling with tonoplast
    area like NHX), for the reference and a doubled total SOS1 capacity."""
    geo, apo, base, rer = load_inputs()
    fused = geo[geo.kind == "fused"].iloc[0]
    tub = geo[geo.name == "tubulated_11"].iloc[0]
    rows = []
    for sos in [0.5, 1.0]:
        for f_pm in [1.0, 0.75, 0.5, 0.25, 0.1, 0.0]:
            out = {}
            for lab, g in (("fused", fused), ("tub", tub)):
                p = params_for(base, g, sos1_ratio=sos, sos1_pm_frac=f_pm)
                d = CellOsmo(p, apo_curve(apo, p.tissue)).run(n_out=721)
                out[lab] = summarise(d, p, lab)
            rows.append(dict(sos1_ratio=sos, sos1_pm_frac=f_pm,
                             **{f"{k}_{lab}": v for lab in out
                                for k, v in out[lab].items() if k != "geometry"}))
    d = pd.DataFrame(rows)
    d["dL_rel_pct"] = 100 * (d.L_end_tub / d.L_end_fused - 1)
    d["t_recover_ratio"] = d.t_recover_Y_h_tub / d.t_recover_Y_h_fused
    d["vac_cyt_fused"] = d.cNaV_end_fused / d.cNaC_end_fused
    d["vac_cyt_tub"] = d.cNaV_end_tub / d.cNaC_end_tub
    d.to_csv(os.path.join(OUT_DIR, "cell_osmo_sos1loc.csv"), index=False)
    print(d[["sos1_ratio", "sos1_pm_frac", "t_recover_Y_h_fused",
             "t_recover_Y_h_tub", "t_recover_ratio", "cNaC_end_fused",
             "cNaC_end_tub", "vac_cyt_fused", "vac_cyt_tub",
             "dL_rel_pct"]].round(3).to_string(index=False))


if __name__ == "__main__":
    os.makedirs(OUT_DIR, exist_ok=True)
    parts = {"checks": part_checks, "main": part_main, "sweep": part_sweep,
             "rer": part_rer, "load": part_load, "sos1loc": part_sos1loc}
    for part in sys.argv[1:] or ["main"]:
        parts[part]()
