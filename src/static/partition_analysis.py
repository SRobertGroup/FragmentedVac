"""
Post-processing of the alpha sweep (pressure_partition.py) and the toy model.

  * fragmented/fused ratio and advantage (pp), for every alpha and P
  * turgor-equivalent of fragmentation: the pressure P* at which a fused cell
    (same alpha) reaches the growth of a fragmented cell at P, interpolated
    on the fused curve (extended to 0.11 MPa for this). Extra turgor is
    100 (P*/P - 1) %.

Writes data/out/csv/turgor_equivalent.csv and prints the tables quoted in the
response letter.

Usage:  python src/static/partition_analysis.py   (needs only numpy + pandas)
"""

import os
import numpy as np
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
CSV = os.path.join(REPO, "data/out/csv")
P_SHOW = [0.0075, 0.03, 0.05, 0.075]


def turgor_equivalent(df):
    rows = []
    for alpha, d in df.groupby("alpha"):
        fu = d[d.config == "hvac"].sort_values("P")
        fr = d[d.config == "fvac"].sort_values("P")
        for _, r in fr.iterrows():
            g = r.rel_growth
            g_fused_same_p = np.interp(r.P, fu.P, fu.rel_growth)
            if fu.rel_growth.min() <= g <= fu.rel_growth.max():
                p_star = float(np.interp(g, fu.rel_growth, fu.P))
            else:
                p_star = np.nan
            rows.append(dict(alpha=alpha, P=r.P, growth_fused=g_fused_same_p,
                             growth_frag=g, ratio=g / g_fused_same_p,
                             advantage_pp=100 * (g - g_fused_same_p),
                             P_fused_equiv=p_star,
                             extra_turgor_pct=100 * (p_star / r.P - 1)))
    return pd.DataFrame(rows)


def main():
    df = pd.read_csv(os.path.join(CSV, "pressure_partition.csv"))
    te = turgor_equivalent(df)
    out = os.path.join(CSV, "turgor_equivalent.csv")
    te.to_csv(out, index=False)
    print(f"wrote {out}\n")

    sel = te[te.P.round(6).isin(P_SHOW)]
    for col, fmt in (("ratio", "{:.3f}"), ("advantage_pp", "{:+.2f}"),
                     ("extra_turgor_pct", "{:.1f}")):
        print(f"--- {col} (rows alpha, columns P) ---")
        print(sel.pivot(index="alpha", columns="P", values=col)
              .to_string(float_format=lambda v: fmt.format(v)))
        print()

    jit = pd.read_csv(os.path.join(CSV, "pressure_partition_jitter.csv"))
    fused = df[(df.config == "hvac") & (df.P.round(6) == 0.075)]
    print("--- five irregular nine-lobe arrangements, P = 0.075 ---")
    for a, d in jit.groupby("alpha"):
        f = fused[fused.alpha == a].rel_growth.iloc[0]
        g = d.rel_growth.dropna()
        print(f"alpha={a:.0f}: n={len(g)}  mean {100*g.mean():.2f} "
              f"+/- {100*g.std():.2f} %  range {100*g.min():.2f}-"
              f"{100*g.max():.2f} %  fused {100*f:.2f} %  "
              f"all above fused: {bool((g > f).all())}")

    occ = pd.read_csv(os.path.join(CSV, "pressure_partition_occupancy.csv"))
    print("\n--- occupancy, P = 0.075 (growth %) ---")
    print((occ.pivot_table(index=["occupancy", "alpha"], columns="config",
                           values="rel_growth") * 100)
          .to_string(float_format=lambda v: f"{v:.2f}"))

    soft = pd.read_csv(os.path.join(CSV, "pressure_partition_softcyto.csv"))
    print("\n--- cytoplasm stiffness, alpha = 0, P = 0.075 ---")
    s = soft[soft.alpha == 0].pivot(index="E_cyt", columns="config",
                                    values="rel_growth") * 100
    s["advantage_pp"] = s.fvac - s.hvac
    print(s.to_string(float_format=lambda v: f"{v:.3f}"))

    toy = os.path.join(CSV, "toy_conductance_sweep.csv")
    if os.path.exists(toy):
        t = pd.read_csv(toy)
        print(f"\n--- toy model: {len(t)} runs ---")
        print(f"max alpha anywhere: {t.alpha_max.max():.2e}; "
              f"max lysis cap: {t.alpha_lysis_cap.max():.2e}; "
              f"any lysis: {t.lysis.any()}")


if __name__ == "__main__":
    main()
