"""
Three-node hydraulic toy model (apoplast - cytosol - vacuole): runs and checks.

  checks : no salt -> the state stays at rest; K_A -> 0 -> no tonoplast dP;
           f_t -> large -> psi_C = psi_V throughout; water volume is conserved
  salt   : 75 mM NaCl step, fused (N = 1) vs fragmented (N = 9), MECHA values
           -> data/out/csv/toy_salt_step.csv          (time courses)
  sweep  : f_t x kAQP x kw x P0 x eps_w around the MECHA values, N in {1, 9}
           -> data/out/csv/toy_conductance_sweep.csv  (one row per run)

Usage:  bash src/wsl/run_mecha.sh src/static/hydraulic_toy.py [part ...]
"""

import itertools
import os
import sys
from dataclasses import replace

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "function"))

from toy_hydraulics import ToyParams, ThreeNodeModel, summarise

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
CSV = os.path.join(REPO, "data/out/csv")
BASE = ToyParams(hydraulics_file=os.path.join(REPO, "data/in/Hydraulics_toy.xml"))


def part_checks():
    ok = True
    m = ThreeNodeModel(BASE)
    print(f"MECHA values: kw={m.kw:.3g} cm2/hPa/d  kmb={m.kmb:.3g}  "
          f"kAQP={m.kaqp:.3g} cm/hPa/d  k_t={m.kt:.3g} cm/hPa/d")
    print(f"K_m={m.membrane.K_computed:.3e}  K_t={m.tonoplast.K_computed:.3e} "
          "cm3/hPa/d")

    # 1. No salt: the initial state is an equilibrium.
    m0 = ThreeNodeModel(replace(BASE, nacl_mM=0.0))
    d = pd.DataFrame(m0.salt_step())
    drift = max(abs(d.VC_rel - 1).max(), abs(d.VV_rel - 1).max())
    ok &= drift < 1e-8
    print(f"1. no salt: max relative volume drift {drift:.2e}")

    # 2. A slack tonoplast (K_A -> 0, gamma0 = 0) carries no dP.
    m2 = ThreeNodeModel(replace(BASE, K_A=1e-9, gamma0=0.0))
    d = pd.DataFrame(m2.salt_step())
    ok &= d.dPt_MPa.abs().max() < 1e-9
    print(f"2. slack tonoplast: max dP_t {d.dPt_MPa.abs().max():.2e} MPa")

    # 3. A very permeable tonoplast keeps psi_C = psi_V.
    m3 = ThreeNodeModel(replace(BASE, f_t=1e5))
    d = pd.DataFrame(m3.salt_step())
    ok &= d.dpsi_CV_MPa.abs().max() < 1e-3 * abs(m3.dpsi_salt) / 1e4
    print(f"3. f_t = 1e5: max |psi_C - psi_V| {d.dpsi_CV_MPa.abs().max():.2e} MPa")

    # 4. Final equilibrium: psi_C = psi_V = psi_A.
    d = pd.DataFrame(m.salt_step())
    end = d.iloc[-1]
    psiA = m.dpsi_salt / 1e4
    err = max(abs(end.psiC_MPa - psiA), abs(end.psiV_MPa - psiA))
    ok &= err < 1e-5
    print(f"4. end of salt step: |psi - psi_A| {err:.2e} MPa  "
          f"(psi_A = {psiA:.4f} MPa)")
    print("PASS" if ok else "FAIL")


def part_salt():
    frames, rows = [], []
    for n in (1, 9):
        m = ThreeNodeModel(replace(BASE, n_lobes=n))
        r = m.salt_step()
        d = pd.DataFrame(r)
        d.insert(0, "n_lobes", n)
        frames.append(d)
        s = summarise(r, m)
        rows.append(s)
        print(f"N={n}: r={s['lobe_radius_um']:.2f} um  "
              f"A_t={s['tonoplast_area_um2']:.0f} um2  "
              f"alpha_rest={s['alpha_rest']:.2e}  "
              f"alpha_lysis_cap={s['alpha_lysis_cap']:.2e}  "
              f"alpha_max={s['alpha_max']:.2e}  "
              f"peak |dpsi_CV|={1e3*s['dpsi_CV_peak_MPa']:.3f} kPa  "
              f"min V_C/V_C0={s['VC_rel_min']:.4f}  "
              f"t_eq={s['t_eq_tonoplast_s']:.3g} s  "
              f"t1/2 turgor={s['t_half_turgor_s']:.3g} s  "
              f"P_final={s['P_final_MPa']:.3f} MPa", flush=True)
    out = os.path.join(CSV, "toy_salt_step.csv")
    pd.concat(frames).to_csv(out, index=False)
    pd.DataFrame(rows).to_csv(os.path.join(CSV, "toy_salt_step_summary.csv"),
                              index=False)
    print(f"wrote {out}")


def part_sweep():
    grid = dict(n_lobes=(1, 9),
                f_t=tuple(np.round(np.geomspace(1, 100, 9), 4)),
                kaqp_factor=(0.1, 0.3, 1.0, 3.0, 10.0),
                kw_factor=(0.1, 1.0, 10.0),
                P0=(0.3, 0.5, 0.7),
                eps_w=(1.27, 5.0))
    rows = []
    keys = list(grid)
    for vals in itertools.product(*grid.values()):
        p = replace(BASE, **dict(zip(keys, vals)))
        m = ThreeNodeModel(p)
        s = summarise(m.salt_step(n_out=200), m)
        s["eps_w"] = p.eps_w
        rows.append(s)
    out = os.path.join(CSV, "toy_conductance_sweep.csv")
    df = pd.DataFrame(rows)
    df.to_csv(out, index=False)
    print(f"wrote {out}  ({len(df)} runs)")
    print("alpha_max over the whole sweep: "
          f"{df.alpha_max.max():.2e};  any lysis: {df.lysis.any()}")
    ref = df[(df.kaqp_factor == 1) & (df.kw_factor == 1) & (df.P0 == 0.5)
             & (df.eps_w == 1.27)]
    print(ref.pivot(index="f_t", columns="n_lobes",
                    values="dpsi_CV_peak_MPa").mul(1e3)
          .to_string(float_format=lambda v: f"{v:.3f}"))


PARTS = {"checks": part_checks, "salt": part_salt, "sweep": part_sweep}

if __name__ == "__main__":
    for name in (sys.argv[1:] or list(PARTS)):
        print(f"\n=== {name} ===", flush=True)
        PARTS[name]()
