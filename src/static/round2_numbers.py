"""
Collect every FEM number quoted in the round-2 manuscript and response letter.

Reads the CSVs written by pressure_partition.py and fluid_cytoplasm.py and
writes data/out/csv/round2_numbers.json, so that the documents are filled
from the data and never by hand.

Usage (any env with pandas):  python src/static/round2_numbers.py [csv_dir]
"""

import json
import os
import sys

import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
CSV = os.path.join(REPO, "data/out/csv")
if len(sys.argv) > 1:          # optional: another CSV folder, e.g. data/out/csv/pre_bcfix
    CSV = os.path.abspath(sys.argv[1])
P = 0.075


def pct(x):
    return round(100 * float(x), 2)


def at(df, **kw):
    m = pd.Series(True, index=df.index)
    for k, v in kw.items():
        m &= (df[k] - v).abs() < 1e-9 if isinstance(v, float) else df[k] == v
    sel = df[m]
    assert len(sel) == 1, (kw, len(sel))
    if "solver" in sel:
        assert "inverted" not in str(sel.solver.iloc[0]), ("folded solution", kw)
    return float(sel.rel_growth.iloc[0])


def bad(df):
    """Rows without a usable solution: not converged, or folded elements."""
    folded = df.solver.astype(str).str.contains("inverted") if "solver" in df else False
    return df.rel_growth.isna() | folded


def main():
    out = {}
    main_df = pd.read_csv(os.path.join(CSV, "pressure_partition.csv"))
    for a in (1.0, 0.0):
        tag = "A1" if a == 1.0 else "A0"
        hv, fv = at(main_df, alpha=a, config="hvac", P=P), at(main_df, alpha=a, config="fvac", P=P)
        out[f"{tag}_HV"], out[f"{tag}_FV"] = pct(hv), pct(fv)
        out[f"{tag}_RATIO"] = round(fv / hv, 3)
        out[f"{tag}_DIFF"] = round(100 * (fv - hv), 2)
    fv1 = main_df[(main_df.alpha == 1.0) & (main_df.config == "fvac")]
    out["A1_FV_PMAX"] = float(fv1.P.max())
    out["A1_FV_PMIN"] = float(fv1.P.min())
    out["MAIN_FAILED"] = int(bad(main_df).sum())
    # fragmented > fused at every common pressure, for alpha = 1 and 0
    for a, tag in ((1.0, "A1"), (0.0, "A0")):
        d = main_df[main_df.alpha == a].pivot_table(index="P", columns="config",
                                                    values="rel_growth").dropna()
        out[f"{tag}_FV_ABOVE_ALL"] = bool((d.fvac > d.hvac).all())

    soft = pd.read_csv(os.path.join(CSV, "pressure_partition_softcyto.csv"))
    for e in (1.0, 0.3, 0.1, 0.03, 0.01):
        s = soft[(soft.alpha == 0.0) & ((soft.E_cyt - e).abs() < 1e-12)]
        assert not bad(s).any(), ("folded or failed soft run at alpha = 0", e)
        hv = float(s[s.config == "hvac"].rel_growth.iloc[0])
        fv = float(s[s.config == "fvac"].rel_growth.iloc[0])
        out[f"SOFT_{e:g}"] = round(100 * (fv - hv), 2)
    s1 = soft[soft.alpha == 1.0]
    out["SOFT_A1_FAILED"] = int(bad(s1).sum())
    out["SOFT_A1_RUNS"] = int(len(s1))

    jit = pd.read_csv(os.path.join(CSV, "pressure_partition_jitter.csv"))
    assert not bad(jit[jit.alpha == 0.0]).any(), "folded or failed jitter run at alpha = 0"
    j0 = jit[jit.alpha == 0.0].rel_growth
    out["JIT_A0_MIN"], out["JIT_A0_MAX"] = pct(j0.min()), pct(j0.max())
    out["JIT_A0_ALL_ABOVE_FUSED"] = bool((j0 > at(main_df, alpha=0.0, config="hvac", P=P)).all())
    out["JIT_A1_FAILED"] = int(bad(jit[jit.alpha == 1.0]).sum())

    occ = pd.read_csv(os.path.join(CSV, "pressure_partition_occupancy.csv"))
    for o in ("occ60", "occ70"):
        for c in ("hvac", "fvac"):
            r = occ[(occ.occupancy == o) & (occ.config == c) & (occ.alpha == 0.0)]
            out[f"{o.upper()}_{c[:2].upper()}"] = pct(r.rel_growth.iloc[0])
    out["OCC_GAIN_HV"] = round(out["OCC70_HV"] - out["OCC60_HV"], 2)

    fl = pd.read_csv(os.path.join(CSV, "fluid_cytoplasm_curves.csv"))
    for model, tag in (("elastic", "EL"), ("fluid", "FL")):
        out[f"{tag}_HV"] = pct(at(fl, model=model, config="hvac", P=P))
        out[f"{tag}_FV"] = pct(at(fl, model=model, config="fvac", P=P))

    # Wall volumetric modulus implied by the isosmotic FEM (as used to
    # calibrate the hydraulic model): P / relative area change, fused cell.
    out["EPS_W_IMPLIED"] = round(P / at(main_df, alpha=0.0, config="hvac", P=P), 2)

    path = os.path.join(CSV, "round2_numbers.json")
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
    for k, v in out.items():
        print(f"{k:24s} {v}")
    print(f"wrote {path}")


if __name__ == "__main__":
    main()
