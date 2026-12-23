"""
Three-node hydraulic toy model: apoplast - cytosol - vacuole.

Round-2 revision (Reviewer 1). The FEM partitions turgor between the
tonoplast (alpha * P) and the cytoplasm ((1 - alpha) * P). This model
estimates the physiological alpha. It asks how large a hydrostatic difference
the tonoplast can carry, at rest and during a 75 mM NaCl step, for a fused
(N = 1) and a fragmented (N = 9) vacuole of the same volume.

Built on openalea.mecha (MECHA):
  * conductivities from a MECHA Hydraulics.xml via HydraulicData
    (kw, km = kmb, kAQP)
  * nodes and edges as MECHA descriptors: HydraulicWall (apoplast),
    HydraulicCell (cytosol, vacuole), HydraulicMembrane (apoplast -> cytosol)
  * the wall + plasma membrane series conductance of
    HydraulicMatrixBuilder._fill_membrane (hydraulic_solver.py)
  * the same units: lengths in um, conductivities in cm hPa^-1 d^-1,
    conductances in cm^3 hPa^-1 d^-1, potentials in hPa, time in d

MECHA has no tonoplast. It is added here as a local HydraulicTonoplast edge
(cytosol -> vacuole), with conductivity k_t = f_t * (kmb + kAQP).

Water flow (reflection coefficient 1 on both membranes):
    J_m = K_m (psi_A - psi_C)         apoplast -> cytosol
    J_t = K_t (psi_C - psi_V)         cytosol  -> vacuole
    dV_C/dt = J_m - J_t,   dV_V/dt = J_t
    psi_i = P_i - pi_i,    pi_i = pi_i0 V_i0 / V_i   (solutes conserved)

Mechanics:
    wall     : P_C = max(eps_w (V_C + V_V - V_ref) / V_ref, 0)
    tonoplast: N equal spherical lobes, A_t = N^(1/3) (36 pi)^(1/3) V_V^(2/3),
               r = (3 V_V / (4 pi N))^(1/3)
               gamma = K_A max(A_t / A_ref - 1, 0)   (slack when folded)
               P_V = P_C + 2 gamma / r                (Laplace)
    A_ref is set so the resting tension is gamma_0. At rest psi_V = psi_C,
    so pi_V - pi_C = 2 gamma_0 / r: the vacuole sits at the lower osmotic
    potential, and the pressure difference is held by tonoplast tension.

Adrien Heymans / round-2 revision, 2026
"""

from dataclasses import dataclass, field, replace
import math

import numpy as np
from scipy.integrate import solve_ivp

from openalea.mecha.utils.data_loader import HydraulicData
from openalea.mecha.utils.hydraulic_cell import (HydraulicWall, HydraulicCell,
                                                 HydraulicMembrane)

# Same constant as HydraulicCellManager.set_osmotic_from_concentration.
R_HPA = 8.314e4            # hPa cm^3 mol^-1 K^-1
UM2_TO_CM2 = 1.0e-8
UM3_TO_CM3 = 1.0e-12
HPA_PER_MPA = 1.0e4
S_PER_DAY = 86400.0


def membrane_series_conductance(kw, kmb, kaqp, half_thickness_um, area_um2):
    """Wall + plasma membrane conductance in series, as in MECHA.

    Same expression as HydraulicMatrixBuilder._fill_membrane
    (hydraulic_solver.py, `K = 1 / (1 / (kw / (p_half * 1e-4)) + 1 / (kmb +
    kaqp)) * 1e-8 * area`). kw is in cm^2 hPa^-1 d^-1, kmb and kaqp in
    cm hPa^-1 d^-1, the thickness in um and the area in um^2. Returns
    cm^3 hPa^-1 d^-1.
    """
    return 1.0 / (1.0 / (kw / (half_thickness_um * 1.0e-4))
                  + 1.0 / (kmb + kaqp)) * UM2_TO_CM2 * area_um2


class HydraulicTonoplast:
    """Cytosol <-> vacuole edge. MECHA has no tonoplast, so it is added here.

    Mirrors HydraulicMembrane, but joins two HydraulicCell nodes.
    """

    __slots__ = ("cytosol", "vacuole", "area", "kt", "K_computed", "Q", "sigma")

    def __init__(self, *, cytosol, vacuole, area, kt, sigma=1.0):
        self.cytosol = cytosol
        self.vacuole = vacuole
        self.area = area            # um^2
        self.kt = kt                # cm hPa^-1 d^-1
        self.sigma = sigma
        self.K_computed = kt * area * UM2_TO_CM2   # cm^3 hPa^-1 d^-1
        self.Q = None

    def __repr__(self):
        return (f"HydraulicTonoplast(area={self.area:.1f} um2, "
                f"kt={self.kt:.2e}, K={self.K_computed:.2e})")


@dataclass
class ToyParams:
    """Parameters of the toy model. Defaults are documented in the CSV."""
    hydraulics_file: str = None
    h: int = 0                       # MECHA scenario index
    # Geometry of an elongating root cell (a cylinder) [um]
    cell_radius: float = 10.0
    cell_length: float = 40.0
    vac_fraction: float = 0.70       # of the protoplast, as in the FEM
    n_lobes: int = 1                 # 1 = fused, 9 = vti11-like
    wall_half_thickness: float = 0.1  # um (FEM wall is 0.2 um)
    # Conductance multipliers on the MECHA values
    f_t: float = 100.0               # k_tonoplast / (kmb + kAQP)
    kaqp_factor: float = 1.0
    kw_factor: float = 1.0
    # Mechanics
    P0: float = 0.5                  # initial turgor [MPa]
    eps_w: float = 1.27              # wall volumetric modulus [MPa]
    K_A: float = 0.2                 # tonoplast area modulus [N/m]
    gamma0: float = 0.5e-3           # resting tonoplast tension [N/m]
    gamma_lys: float = 5.0e-3        # lytic tension [N/m]
    # Osmotic step
    nacl_mM: float = 75.0
    osm_coeff: float = 0.93          # NaCl osmotic coefficient
    T: float = 293.15
    t_end_s: float = 600.0


def _laplace_hpa(gamma_n_per_m, r_um):
    """2 gamma / r in hPa, for gamma in N/m and r in um."""
    return 2.0 * gamma_n_per_m / (r_um * 1.0e-6) / 100.0


class ThreeNodeModel:
    """Apoplast - cytosol - vacuole, assembled from MECHA descriptors."""

    def __init__(self, p: ToyParams):
        self.p = p
        hd = HydraulicData(hydraulics_file=p.hydraulics_file)
        self.kw = hd.get_kw_value(p.h) * p.kw_factor
        self.kmb = hd.kmb
        self.kaqp = hd.get_aquaporin_contributions(p.h)["kaqp"] * p.kaqp_factor
        self.kt = p.f_t * (hd.kmb + hd.get_aquaporin_contributions(p.h)["kaqp"])

        # Geometry [um]
        rc, L = p.cell_radius, p.cell_length
        self.V0 = math.pi * rc ** 2 * L
        self.A_pm = 2 * math.pi * rc * L + 2 * math.pi * rc ** 2
        self.VV0 = p.vac_fraction * self.V0
        self.VC0 = self.V0 - self.VV0

        # Nodes
        self.apoplast = HydraulicWall(x=rc, y=0.0, length=L,
                                      thickness=p.wall_half_thickness,
                                      node_id=0, is_border=True)
        self.cytosol = HydraulicCell(x=0.0, y=0.0, area=math.pi * rc ** 2,
                                     perimeter=2 * math.pi * rc,
                                     cell_type="cytosol", node_id=1,
                                     cell_id=0, cgroup=4)
        self.vacuole = HydraulicCell(x=0.0, y=0.0, area=math.pi * rc ** 2,
                                     perimeter=2 * math.pi * rc,
                                     cell_type="vacuole", node_id=2,
                                     cell_id=1, cgroup=4)
        # Edges
        self.membrane = HydraulicMembrane(wall=self.apoplast,
                                          cell=self.cytosol,
                                          length=L, dist=p.wall_half_thickness)
        self.membrane.km = self.kmb
        self.membrane.kaqp = self.kaqp
        self.membrane.sigma = 1.0
        self.membrane.K_computed = membrane_series_conductance(
            self.kw, self.kmb, self.kaqp, p.wall_half_thickness, self.A_pm)
        self.tonoplast = HydraulicTonoplast(cytosol=self.cytosol,
                                            vacuole=self.vacuole,
                                            area=self.tonoplast_area(self.VV0),
                                            kt=self.kt)

        # Mechanics, in hPa
        self.eps = p.eps_w * HPA_PER_MPA
        P0 = p.P0 * HPA_PER_MPA
        self.Vref = self.V0 / (1.0 + P0 / self.eps)
        A0 = self.tonoplast_area(self.VV0)
        self.Aref = A0 / (1.0 + p.gamma0 / p.K_A)

        # Initial state: water equilibrium with psi_A0 = 0
        self.psiA0 = 0.0
        PV0 = P0 + _laplace_hpa(p.gamma0, self.lobe_radius(self.VV0))
        self.piC0 = P0 - self.psiA0
        self.piV0 = PV0 - self.psiA0
        self.dpsi_salt = -2.0 * p.osm_coeff * (p.nacl_mM * 1.0e-6) * R_HPA * p.T

    # --- geometry -----------------------------------------------------------
    def lobe_radius(self, VV):
        return (3.0 * VV / (4.0 * math.pi * self.p.n_lobes)) ** (1.0 / 3.0)

    def tonoplast_area(self, VV):
        return (self.p.n_lobes ** (1.0 / 3.0) * (36.0 * math.pi) ** (1.0 / 3.0)
                * VV ** (2.0 / 3.0))

    # --- state -> potentials ------------------------------------------------
    def state(self, VC, VV):
        p = self.p
        PC = max(self.eps * (VC + VV - self.Vref) / self.Vref, 0.0)
        At = self.tonoplast_area(VV)
        gamma = p.K_A * max(At / self.Aref - 1.0, 0.0)
        r = self.lobe_radius(VV)
        dPt = _laplace_hpa(gamma, r)
        PV = PC + dPt
        piC = self.piC0 * self.VC0 / VC
        piV = self.piV0 * self.VV0 / VV
        return dict(PC=PC, PV=PV, dPt=dPt, gamma=gamma, r=r, At=At,
                    piC=piC, piV=piV, psiC=PC - piC, psiV=PV - piV)

    def K_t(self, VV):
        """Tonoplast conductance; its area follows the vacuolar volume."""
        return self.kt * self.tonoplast_area(VV) * UM2_TO_CM2

    def rhs(self, t, y, psiA):
        VC, VV = y
        s = self.state(VC, VV)
        Jm = self.membrane.K_computed * (psiA - s["psiC"])   # cm^3 d^-1
        Jt = self.K_t(VV) * (s["psiC"] - s["psiV"])
        # cm^3 -> um^3
        return [(Jm - Jt) / UM3_TO_CM3, Jt / UM3_TO_CM3]

    # --- scenarios ------------------------------------------------------------
    def salt_step(self, n_out=400):
        """Apply the NaCl step at t = 0 and integrate to t_end_s."""
        psiA = self.psiA0 + self.dpsi_salt
        t_end = self.p.t_end_s / S_PER_DAY
        t_eval = np.concatenate([[0.0], np.geomspace(1e-3, self.p.t_end_s,
                                                     n_out)]) / S_PER_DAY
        sol = solve_ivp(self.rhs, (0.0, t_end), [self.VC0, self.VV0],
                        args=(psiA,), method="BDF", t_eval=t_eval,
                        rtol=1e-9, atol=1e-9)
        if not sol.success:
            raise RuntimeError(sol.message)
        rows = []
        for t, VC, VV in zip(sol.t, *sol.y):
            s = self.state(VC, VV)
            rows.append(dict(t_s=t * S_PER_DAY, VC=VC, VV=VV,
                             VC_rel=VC / self.VC0, VV_rel=VV / self.VV0,
                             PC_MPa=s["PC"] / HPA_PER_MPA,
                             PV_MPa=s["PV"] / HPA_PER_MPA,
                             dPt_MPa=s["dPt"] / HPA_PER_MPA,
                             alpha=s["dPt"] / s["PV"] if s["PV"] > 0 else np.nan,
                             gamma_mN=s["gamma"] * 1e3,
                             psiC_MPa=s["psiC"] / HPA_PER_MPA,
                             psiV_MPa=s["psiV"] / HPA_PER_MPA,
                             dpsi_CV_MPa=(s["psiC"] - s["psiV"]) / HPA_PER_MPA,
                             piC_MPa=s["piC"] / HPA_PER_MPA,
                             piV_MPa=s["piV"] / HPA_PER_MPA))
        # Record the final state on the MECHA descriptors.
        last = self.state(sol.y[0, -1], sol.y[1, -1])
        self.cytosol.psi_p, self.cytosol.psi_os = last["PC"], -last["piC"]
        self.cytosol.psi_total = last["psiC"]
        self.vacuole.psi_p, self.vacuole.psi_os = last["PV"], -last["piV"]
        self.vacuole.psi_total = last["psiV"]
        self.apoplast.psi_total = psiA
        return rows

    def resting(self):
        """Initial (pre-salt) state: alpha_0 and the osmotic offset."""
        s = self.state(self.VC0, self.VV0)
        return dict(alpha0=s["dPt"] / s["PV"], dPt0_MPa=s["dPt"] / HPA_PER_MPA,
                    dpi_VC0_MPa=(s["piV"] - s["piC"]) / HPA_PER_MPA,
                    alpha_lys=_laplace_hpa(self.p.gamma_lys, s["r"])
                    / (s["PV"]),
                    r0_um=s["r"], At0_um2=s["At"])


def summarise(rows, model):
    """Scalar metrics of a salt-step run."""
    import pandas as pd
    d = pd.DataFrame(rows)
    rest = model.resting()
    final = d.iloc[-1]
    # Time for the cytosol-vacuole water-potential gap to fall below 1 % of
    # its peak after the peak (tonoplast re-equilibration).
    gap = d.dpsi_CV_MPa.abs()
    i_pk = int(gap.idxmax())
    after = d.loc[i_pk:]
    below = after[after.dpsi_CV_MPa.abs() < 0.01 * gap.max()]
    t_eq = float(below.t_s.iloc[0]) if len(below) else np.nan
    # Turgor half-time of the whole cell.
    dP = d.PC_MPa.iloc[0] - final.PC_MPa
    half = d[d.PC_MPa <= d.PC_MPa.iloc[0] - 0.5 * dP]
    return dict(
        n_lobes=model.p.n_lobes, f_t=model.p.f_t,
        kaqp_factor=model.p.kaqp_factor, kw_factor=model.p.kw_factor,
        P0=model.p.P0,
        K_m=model.membrane.K_computed, K_t0=model.tonoplast.K_computed,
        tonoplast_area_um2=rest["At0_um2"], lobe_radius_um=rest["r0_um"],
        alpha_rest=rest["alpha0"], dpi_VC_rest_MPa=rest["dpi_VC0_MPa"],
        alpha_lysis_cap=rest["alpha_lys"],
        alpha_max=float(d.alpha.max()), alpha_final=float(final.alpha),
        gamma_max_mN=float(d.gamma_mN.max()),
        lysis=bool(d.gamma_mN.max() > model.p.gamma_lys * 1e3),
        dpsi_CV_peak_MPa=float(gap.max()),
        VC_rel_min=float(d.VC_rel.min()),
        P_final_MPa=float(final.PC_MPa),
        t_half_turgor_s=float(half.t_s.iloc[0]) if len(half) else np.nan,
        t_eq_tonoplast_s=t_eq)
