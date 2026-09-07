"""
Figures for the revision.

  fig_4l_corrected : relative growth vs vacuolar turgor pressure, fused vs
                     fragmented, computed from the exact deformed outline.
                     Replaces data/out/rel_growth.svg.
  fig_alpha_shape  : pre-print (alpha-shape) vs exact areas, showing where and
                     why the two diverge.
  fig_dose         : growth against tonoplast length across the N-series, with
                     the random-arrangement and connected-network points.

Usage:  python src/make_figures.py
"""

import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CSV = os.path.join(REPO, "data/out/csv")
FIG = os.path.join(REPO, "data/out/figures")

FUSED_C, FRAG_C = "#00b3b3", "#f4788a"
CONN_C = "#7b5cd6"


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(direction="out", length=4)


def fig_4l_corrected():
    df = pd.read_csv(os.path.join(CSV, "results_exact.csv"))
    fig, ax = plt.subplots(figsize=(4.2, 3.2), dpi=200)
    for cfg, colour, label in [("hvac", FUSED_C, "Fused"),
                               ("fvac", FRAG_C, "Fragmented")]:
        s = df[df.config == cfg].sort_values("P")
        ax.plot(s.P, s.rel_growth * 100, "-o", color=colour, ms=3, lw=1.5,
                label=label)
    ax.set_xlabel("Vacuolar turgor pressure (MPa)")
    ax.set_ylabel("Relative growth (%)")
    ax.legend(frameon=False, loc="lower right")
    _style(ax)
    fig.tight_layout()
    out = os.path.join(FIG, "fig_4l_corrected.svg")
    fig.savefig(out); fig.savefig(out.replace(".svg", ".png"))
    plt.close(fig)
    return out


def fig_alpha_shape():
    """Why the published fragmented curve sits too high."""
    pub = pd.read_csv(os.path.join(CSV, "results.csv"))[["config", "P", "rel_growth"]]
    new = pd.read_csv(os.path.join(CSV, "results_exact.csv"))[["config", "P", "rel_growth"]]
    d = pub.merge(new, on=["config", "P"], suffixes=("_pub", "_exact"))
    d["diff"] = (d.rel_growth_exact - d.rel_growth_pub) * 100

    fig, axes = plt.subplots(1, 2, figsize=(7.4, 3.1), dpi=200)
    for cfg, colour, label in [("hvac", FUSED_C, "Fused"),
                               ("fvac", FRAG_C, "Fragmented")]:
        s = d[d.config == cfg].sort_values("P")
        axes[0].plot(s.P, s.rel_growth_pub * 100, "--", color=colour, lw=1.2,
                     label=f"{label}, alpha-shape")
        axes[0].plot(s.P, s.rel_growth_exact * 100, "-", color=colour, lw=1.8,
                     label=f"{label}, exact")
        axes[1].plot(s.P, s["diff"], "-o", color=colour, ms=3, lw=1.5,
                     label=label)
    axes[0].set_xlabel("Vacuolar turgor pressure (MPa)")
    axes[0].set_ylabel("Relative growth (%)")
    axes[0].legend(frameon=False, fontsize=7, loc="lower right")
    axes[1].axhline(0, color="0.6", lw=0.8)
    axes[1].set_xlabel("Vacuolar turgor pressure (MPa)")
    axes[1].set_ylabel("exact - alpha-shape (pp)")
    axes[1].legend(frameon=False, fontsize=8)
    for a in axes:
        _style(a)
    fig.tight_layout()
    out = os.path.join(FIG, "fig_alpha_shape_artefact.svg")
    fig.savefig(out); fig.savefig(out.replace(".svg", ".png"))
    plt.close(fig)
    return out


def fig_dose():
    path = os.path.join(CSV, "geometry_study.csv")
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path)
    solved = df.dropna(subset=["rel_growth"])
    fig, axes = plt.subplots(1, len(df.P.unique()), figsize=(7.4, 3.2), dpi=200,
                             squeeze=False)
    for ax, p in zip(axes[0], sorted(df.P.unique())):
        s = solved[solved.P == p]
        for fam, colour, marker, lbl in [
                ("n-series", "0.25", "o", "N equal lobes"),
                ("published", FRAG_C, "s", "published 9 lobes"),
                ("arrangement", "#888888", "^", "arrangement replicates"),
                ("connected", CONN_C, "D", "interconnected")]:
            t = s[s.family == fam]
            if t.empty:
                continue
            ax.scatter(t.tonoplast, t.rel_growth * 100, c=colour, marker=marker,
                       s=34, label=lbl, zorder=3, edgecolors="white", lw=0.5)
        ns = s[s.family == "n-series"].sort_values("tonoplast")
        ax.plot(ns.tonoplast, ns.rel_growth * 100, "-", color="0.25", lw=1.2,
                zorder=2)
        for _, row in ns.iterrows():
            n = int(round((row.tonoplast / 17.5929) ** 2))
            ax.annotate(f"N={n}", (row.tonoplast, row.rel_growth * 100),
                        textcoords="offset points", xytext=(4, -9), fontsize=6,
                        color="0.35")
        ax.set_title(f"P = {p} MPa", fontsize=9)
        ax.set_xlabel("Tonoplast length (µm)")
        _style(ax)
    axes[0][0].set_ylabel("Relative growth (%)")
    axes[0][-1].legend(frameon=False, fontsize=7)
    fig.tight_layout()
    out = os.path.join(FIG, "fig_geometry_dose.svg")
    fig.savefig(out); fig.savefig(out.replace(".svg", ".png"))
    plt.close(fig)
    return out


def fig_meshes(names=("grid_N1", "grid_N4", "grid_N9", "grid_N16", "grid_N25"),
               out_name="fig_geometry_meshes"):
    """The meshed geometries behind the N-series.

    Vacuoles are holes cut out of the cytoplasm, so they show as empty space;
    the wall and the corner interfaces are shaded separately.
    """
    import meshio
    import numpy as np
    from matplotlib.collections import PolyCollection

    mesh_dir = os.path.join(REPO, "data/in/study")
    paths = [(n, os.path.join(mesh_dir, f"{n}.msh")) for n in names]
    paths = [(n, p) for n, p in paths if os.path.exists(p)]
    if not paths:
        return None

    study = None
    csv_path = os.path.join(CSV, "geometry_study.csv")
    if os.path.exists(csv_path):
        study = pd.read_csv(csv_path)

    fill = {1: "#c9b8a8", 2: "#dfe8ee", 3: "#e8dcd0"}   # wall, cytoplasm, iface
    fig, axes = plt.subplots(1, len(paths), figsize=(2.25 * len(paths), 3.0),
                             dpi=200, squeeze=False)

    for ax, (name, path) in zip(axes[0], paths):
        m = meshio.read(path)
        pts = m.points[:, :2]
        tri = m.cells_dict["triangle"]
        tags = m.cell_data_dict["gmsh:physical"]["triangle"]

        for label in (2, 3, 1):
            sel = tri[tags == label]
            if len(sel) == 0:
                continue
            ax.add_collection(PolyCollection(
                pts[sel], facecolors=fill[label], edgecolors="none"))
        # a light wireframe so the discretisation is visible
        ax.add_collection(PolyCollection(
            pts[tri], facecolors="none", edgecolors="#00000018", linewidths=0.12))

        n = int(name.replace("grid_N", "")) if name.startswith("grid_N") else None
        title = f"N = {n}" if n else name
        if study is not None:
            row = study[study.name == name]
            if len(row):
                L = row.tonoplast.iloc[0]
                g = row[row.P == 0.075].rel_growth
                title += f"\nL = {L:.1f} µm"
                if len(g) and pd.notna(g.iloc[0]):
                    title += f",  {g.iloc[0]*100:.2f} %"
                else:
                    title += ",  no solution"
        ax.set_title(title, fontsize=8)
        ax.set_xlim(-0.35, 6.35); ax.set_ylim(-0.35, 6.35)
        ax.set_aspect("equal"); ax.axis("off")

    fig.tight_layout()
    out = os.path.join(FIG, f"{out_name}.svg")
    fig.savefig(out); fig.savefig(out.replace(".svg", ".png"))
    plt.close(fig)
    return out


def fig_equal_force():
    """Equal pressure vs equal force: the advantage needs equal pressure."""
    path = os.path.join(CSV, "equal_force_control.csv")
    if not os.path.exists(path):
        return None
    df = pd.read_csv(path)

    labels, growth, load, colours = [], [], [], []
    for _, r in df.iterrows():
        pretty = {"reference": "Fused",
                  "equal pressure": "Fragmented\nequal pressure",
                  "equal force": "Fragmented\nequal force"}[r.basis]
        labels.append(pretty)
        growth.append(r.rel_growth * 100)
        load.append(r.total_load)
        colours.append(FUSED_C if r.config == "fused" else FRAG_C)

    fig, axes = plt.subplots(1, 2, figsize=(6.4, 3.2), dpi=200)
    for ax, vals, ylab in ((axes[0], load, "Total load  P × L  (MPa·µm)"),
                           (axes[1], growth, "Relative growth (%)")):
        bars = ax.bar(range(len(vals)), vals, color=colours, width=0.62)
        ax.set_xticks(range(len(labels)))
        ax.set_xticklabels(labels, fontsize=7)
        ax.set_ylabel(ylab)
        for b, v in zip(bars, vals):
            ax.annotate(f"{v:.2f}", (b.get_x() + b.get_width() / 2, v),
                        ha="center", va="bottom", fontsize=7)
        ax.margins(y=0.16)
        _style(ax)
    axes[1].axhline(growth[0], color=FUSED_C, ls=":", lw=1)
    fig.tight_layout()
    out = os.path.join(FIG, "fig_equal_force_control.svg")
    fig.savefig(out); fig.savefig(out.replace(".svg", ".png"))
    plt.close(fig)
    return out


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    for fn in (fig_4l_corrected, fig_alpha_shape, fig_dose, fig_equal_force,
               fig_meshes):
        try:
            out = fn()
            print(f"wrote {out}" if out else f"skipped {fn.__name__} (no data)")
        except FileNotFoundError as e:
            print(f"skipped {fn.__name__}: {e}")
