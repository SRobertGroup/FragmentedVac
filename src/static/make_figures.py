"""
Figures for the revision.

  fig_4l_corrected : relative growth vs vacuolar turgor pressure, fused vs
                     fragmented, computed from the exact deformed outline.
                     Replaces data/out/rel_growth.svg.
  fig_alpha_shape  : pre-print (alpha-shape) vs exact areas, showing where and
                     why the two diverge.
  fig_dose         : growth against tonoplast length across the N-series, with
                     the random-arrangement and connected-network points.

Usage:  python src/static/make_figures.py
"""

import os
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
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


# --- Round 2 ------------------------------------------------------------------
# Ordinal blue ramp (steps 250 / 450 / 650 of the reference sequential ramp)
# for the three pressures shown; light end held at >= 2:1 contrast.
P_RAMP = {0.0075: "#84b9f3", 0.03: "#257de0", 0.075: "#0f4a96"}
GRID_C, INK, INK2 = "#e6e6e6", "#1f1f1f", "#6b6b6b"


def _end_label(ax, x, y, text, colour, dy=0.0):
    ax.annotate(text, (x, y), xytext=(4, dy), textcoords="offset points",
                va="center", ha="left", fontsize=7, color=INK)
    ax.plot([], [])  # keeps label colour in text ink, mark carries identity


def fig_pressure_partition():
    """FEM with turgor partitioned between tonoplast (alpha) and cytoplasm."""
    df = pd.read_csv(os.path.join(CSV, "pressure_partition.csv"))
    te = pd.read_csv(os.path.join(CSV, "turgor_equivalent.csv"))
    soft = pd.read_csv(os.path.join(CSV, "pressure_partition_softcyto.csv"))
    # largest alpha found with the single-cell water-solute model
    # (src/tz_cell/cell_osmo.py: reference runs, NHX x SOS1 x f_t sweep and
    # growth-rate sensitivity)
    ex = os.path.join(REPO, "data", "out", "tz_cell")
    a_phys = max(
        pd.read_csv(os.path.join(ex, "cell_osmo_summary.csv")).alpha_max.max(),
        pd.read_csv(os.path.join(ex, "cell_osmo_sweep.csv"))[
            ["alpha_max_fused", "alpha_max_tub"]].max().max(),
        pd.read_csv(os.path.join(ex, "cell_osmo_rer.csv"))[
            ["alpha_max_fused", "alpha_max_tub"]].max().max())

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6), dpi=200)
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # (a) growth vs P at the two limits
    for cfg, colour, marker, name in (("hvac", FUSED_C, "o", "Fused"),
                                      ("fvac", FRAG_C, "s", "Fragmented")):
        for alpha, ls in ((1.0, "--"), (0.0, "-")):
            s = df[(df.config == cfg) & (df.alpha == alpha) & (df.P <= 0.0801)]
            s = s.sort_values("P")
            ax_a.plot(s.P, s.rel_growth * 100, ls, color=colour, lw=2,
                      marker=marker, ms=3.5, markevery=5,
                      markeredgecolor="white", markeredgewidth=0.6,
                      label=f"{name}, α = {alpha:.0f}")
    # Curve ends sit too close for direct labels: legend instead.
    ax_a.legend(frameon=False, fontsize=6.5, loc="lower right")
    ax_a.set_xlim(0, 0.085)
    ax_a.set_xlabel("Turgor pressure P (MPa)")
    ax_a.set_ylabel("Relative growth (%)")
    ax_a.set_title("a  Limits: tonoplast-driven (α = 1) vs isosmotic (α = 0)",
                   loc="left", fontsize=8)

    # (b) ratio vs alpha, (c) turgor-equivalent vs alpha
    for ax, col, ylab, title in (
            (ax_b, "ratio", "Fragmented / fused growth",
             "b  Advantage across the partition"),
            (ax_c, "extra_turgor_pct", "Extra turgor for fused to match (%)",
             "c  Turgor-equivalent of fragmentation")):
        for p, colour in P_RAMP.items():
            s = te[te.P.round(6) == p].sort_values("alpha")
            ax.plot(s.alpha, s[col], "-o", color=colour, lw=2, ms=3.5,
                    markeredgecolor="white", markeredgewidth=0.6)
            last = s.iloc[-1]
            ax.annotate(f"P = {p:g} MPa", (last.alpha, last[col]),
                        xytext=(4, 0), textcoords="offset points",
                        fontsize=6.5, color=INK, va="center")
        ax.axvspan(0, 0.02, color="#d9d9d9", lw=0, zorder=0)
        tx, ty, va, ha = ((0.98, 0.08, "bottom", "right") if ax is ax_b
                          else (0.04, 0.97, "top", "left"))
        ax.text(tx, ty, f"grey band: physiological α\n(hydraulic model, α ≤ {a_phys:.1e})",
                transform=ax.transAxes, fontsize=6, color=INK2, va=va, ha=ha)
        ax.set_xlim(-0.02, 1.25)
        ax.set_xlabel("α  (share of turgor carried across the tonoplast)")
        ax.set_ylabel(ylab)
        ax.set_title(title, loc="left", fontsize=8)
    ax_b.axhline(1, color=INK2, lw=0.8, ls=":")

    # (d) dependence on cytoplasm stiffness at alpha = 0
    s = soft[soft.alpha == 0].pivot(index="E_cyt", columns="config",
                                    values="rel_growth") * 100
    adv = (s.fvac - s.hvac)
    ax_d.axhline(0, color=INK2, lw=0.8, ls=":")
    ax_d.plot(adv.index, adv.values, "-o", color=FRAG_C, lw=2, ms=4,
              markeredgecolor="white", markeredgewidth=0.6)
    for e, v in adv.items():
        ax_d.annotate(f"{v:+.2f}", (e, v), xytext=(0, 6),
                      textcoords="offset points", ha="center", fontsize=6.5,
                      color=INK)
    ax_d.set_xscale("log")
    ax_d.set_xlim(5e-4, 2)
    ax_d.axvspan(1e-3, 1e-2, color="#d9d9d9", lw=0, zorder=0)
    ax_d.text(0.03, 0.92, "grey band: measured cytoskeleton\n(1–10 kPa, animal cells;\nMogilner & Manhart 2018)",
              transform=ax_d.transAxes, fontsize=6, color=INK2, va="top",
              ha="left")
    ax_d.set_xlabel("Cytoplasm Young's modulus (MPa)")
    ax_d.set_ylabel("Fragmented − fused (pp), α = 0")
    ax_d.set_title("d  Isosmotic advantage needs a stiff cytoplasm",
                   loc="left", fontsize=8)
    ax_d.margins(y=0.25)

    for ax in axes.flat:
        _style(ax)
        ax.grid(True, color=GRID_C, lw=0.5)
        ax.set_axisbelow(True)
    fig.tight_layout()
    out = os.path.join(FIG, "fig_pressure_partition.svg")
    fig.savefig(out); fig.savefig(out.replace(".svg", ".png"))
    plt.close(fig)
    return out


def _boundary_edges(cells):
    """Edges used by exactly one triangle: outer outline and tonoplast."""
    import numpy as np
    e = np.sort(np.vstack([cells[:, [0, 1]], cells[:, [1, 2]], cells[:, [2, 0]]]), axis=1)
    uniq, counts = np.unique(e, axis=0, return_counts=True)
    return uniq[counts == 1]


def fig_4k():
    """Fig. 4k: deformed cells at alpha = 0, P = 0.075 MPa, strain heatmap.

    The heatmap is rasterised inside the SVG; outlines and text stay vector.
    """
    import numpy as np
    from matplotlib.collections import LineCollection
    from matplotlib.tri import Triangulation
    fields = os.path.join(REPO, "data/out/fields")
    cells = (("fragmented", "Fragmented (vti11-like)"), ("fused", "Fused"),
             ("irregular", "Fragmented, irregular"))
    data = {k: np.load(os.path.join(fields, f"fig4k_{k}.npz")) for k, _ in cells}
    vmax = max(np.percentile(d["strain"], 99.5) for d in data.values())
    vmax = np.ceil(vmax * 20) / 20                     # round up to 0.05
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 3.0), dpi=200)
    for ax, (key, name) in zip(axes, cells):
        d = data[key]
        xy = d["xy"] + d["disp"]
        tri = Triangulation(xy[:, 0], xy[:, 1], d["cells"])
        pc = ax.tripcolor(tri, facecolors=d["strain"], cmap="inferno_r",
                          vmin=0, vmax=vmax, edgecolors="face", lw=0.05,
                          rasterized=True)
        segs = xy[_boundary_edges(d["cells"])]
        ax.add_collection(LineCollection(segs, colors=INK, lw=0.4))
        ax.set_aspect("equal")
        ax.axis("off")
        ax.set_title(f"{name}\n{100 * float(d['rel_growth']):.2f} % growth",
                     fontsize=7.5, color=INK)
    cax = fig.add_axes([0.33, 0.14, 0.34, 0.035])
    cb = fig.colorbar(pc, cax=cax, orientation="horizontal", extend="max")
    cb.set_label("Strain magnitude ‖E‖ (Green–Lagrange)", fontsize=7, color=INK)
    cb.ax.tick_params(labelsize=6.5, length=2)
    cb.outline.set_linewidth(0.5)
    d0 = data["fused"]
    fig.text(0.71, 0.14 + 0.0175, f"α = 0, P = {float(d0['P']):g} MPa\n"
             f"E cytoplasm = {float(d0['E_cyt']):g} MPa, wall = 100 MPa",
             ha="left", va="center", fontsize=6, color=INK2, linespacing=1.4)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.86, bottom=0.24, wspace=0.06)
    out = os.path.join(FIG, "fig_4k.svg")
    fig.savefig(out, dpi=600)
    fig.savefig(out.replace(".svg", ".png"), dpi=300)
    plt.close(fig)
    return out


def fig_4l():
    """Fig. 4l: relative growth vs turgor at alpha = 0, elastic vs fluid cytoplasm."""
    df = pd.read_csv(os.path.join(CSV, "fluid_cytoplasm_curves.csv"))
    fig, ax = plt.subplots(figsize=(3.6, 3.0), dpi=200)
    for cfg, colour, marker, name in (("hvac", FUSED_C, "o", "Fused"),
                                      ("fvac", FRAG_C, "s", "Fragmented")):
        s = df[(df.config == cfg) & (df.model == "elastic")].sort_values("P")
        ax.plot(s.P, s.rel_growth * 100, "-", color=colour, lw=2, marker=marker,
                ms=3.5, markevery=4, markeredgecolor="white",
                markeredgewidth=0.6, label=f"{name}, elastic cytoplasm")
    for cfg, colour, ls, name in (("hvac", FUSED_C, (0, (4, 2)), "Fused"),
                                  ("fvac", FRAG_C, (2, (2, 4)), "Fragmented")):
        s = df[(df.config == cfg) & (df.model == "fluid")].sort_values("P")
        ax.plot(s.P, s.rel_growth * 100, color=colour, lw=1.4, ls=ls,
                label=f"{name}, fluid cytoplasm")
    ax.legend(frameon=False, fontsize=6.5, loc="upper left")
    ax.set_xlim(0, 0.085)
    ax.set_xlabel("Turgor pressure P (MPa)")
    ax.set_ylabel("Relative growth (%)")
    ax.set_title("α = 0 (no pressure difference across the tonoplast)",
                 loc="left", fontsize=7.5, color=INK)
    _style(ax)
    ax.grid(True, color=GRID_C, lw=0.5)
    ax.set_axisbelow(True)
    fig.tight_layout()
    out = os.path.join(FIG, "fig_4l.svg")
    fig.savefig(out); fig.savefig(out.replace(".svg", ".png"))
    plt.close(fig)
    return out


def fig_toy_hydraulics():
    """Three-node apoplast - cytosol - vacuole model, 75 mM NaCl step."""
    from matplotlib.patches import FancyBboxPatch
    d = pd.read_csv(os.path.join(CSV, "toy_conductance_sweep.csv"))
    ref = d[(d.kaqp_factor == 1) & (d.kw_factor == 1) & (d.P0 == 0.5)
            & (d.eps_w == 1.27)]

    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6), dpi=200)
    (ax_a, ax_b), (ax_c, ax_d) = axes

    # (a) scheme
    ax_a.set_xlim(0, 10); ax_a.set_ylim(0, 6); ax_a.axis("off")
    nodes = {r"Apoplast" "\n" r"$\mathregular{\psi_{A}}$ (NaCl step)": 1.6, r"Cytosol" "\n" r"$\mathregular{P_{C}}$, $\mathregular{\pi_{C}}$": 5.0,
             r"Vacuole" "\n" r"$\mathregular{P_{V}}$ = $\mathregular{P_{C}}$" "\n" r"+ 2γ/r": 8.4}
    for text, x in nodes.items():
        ax_a.add_patch(FancyBboxPatch((x - 1.3, 2.3), 2.6, 1.6,
                                      boxstyle="round,pad=0.08",
                                      fc="white", ec=INK, lw=1))
        ax_a.text(x, 3.1, text, ha="center", va="center", fontsize=6,
                  color=INK)
    for x0, x1, lab in ((2.9, 3.7, r"wall $\mathregular{k_{w}}$ +" "\n" r"plasma membrane" "\n" r"$\mathregular{k_{m}}$ + $\mathregular{k_{AQP}}$"),
                        (6.3, 7.1, r"tonoplast" "\n" r"$\mathregular{k_{t}}$ = $\mathregular{f_{t}}$ ($\mathregular{k_{m}}$ + $\mathregular{k_{AQP}}$)")):
        ax_a.annotate("", (x1, 3.1), (x0, 3.1),
                      arrowprops=dict(arrowstyle="<->", color=INK, lw=1))
        ax_a.text((x0 + x1) / 2, 4.3, lab, ha="center", va="bottom",
                  fontsize=5.8, color=INK2)
    ax_a.text(5, 1.2, r"MECHA conductivities; tonoplast tension γ = $\mathregular{K_{A}}$·(area strain),"
                      "\n"
                      "N = 1 (fused) or 9 (fragmented) lobes of equal total volume",
              ha="center", va="center", fontsize=5.8, color=INK2)
    ax_a.set_title("a  Three-node hydraulic model", loc="left", fontsize=8)

    panels = ((ax_b, "dpsi_CV_peak_MPa", 1e3,
               r"Peak $\mathregular{\psi_{C}}$ − $\mathregular{\psi_{V}}$ after salt (kPa)",
               "b  Cytosol–vacuole disequilibrium"),
              (ax_c, "VC_rel_min", 100, "Minimum cytosol volume (% of initial)",
               "c  Transient cytosol shrinkage"),
              (ax_d, "alpha_max", 1, "Maximum α during the salt step",
               "d  Tonoplast pressure share stays ≈ 0"))
    for ax, col, scale, ylab, title in panels:
        for n, colour, marker, name in ((1, FUSED_C, "o", "Fused (N = 1)"),
                                        (9, FRAG_C, "s", "Fragmented (N = 9)")):
            s = ref[ref.n_lobes == n].sort_values("f_t")
            ax.plot(s.f_t, s[col] * scale, "-", color=colour, lw=2,
                    marker=marker, ms=3.5, markeredgecolor="white",
                    markeredgewidth=0.6, label=name)
        ax.axvspan(10, 100, color="#ececec", lw=0, zorder=0)
        ax.set_xscale("log")
        ax.set_xlabel(r"Tonoplast / PM permeability ratio, $\mathregular{f_{t}}$")
        ax.set_ylabel(ylab)
        ax.set_title(title, loc="left", fontsize=8)
    ax_b.legend(frameon=False, fontsize=6.5)
    ax_b.text(30, ax_b.get_ylim()[1] * 0.95, "reported range",
              ha="center", va="top", fontsize=6, color=INK2)
    for n, colour in ((1, FUSED_C), (9, FRAG_C)):
        cap = ref[ref.n_lobes == n].alpha_lysis_cap.iloc[0]
        ax_d.axhline(cap, color=colour, lw=1, ls="--")
        ax_d.annotate(f"lysis cap, N = {n}", (1.05, cap), xytext=(0, 3),
                      textcoords="offset points", fontsize=6, color=INK)
    ax_d.set_ylim(0, None)

    for ax in (ax_b, ax_c, ax_d):
        _style(ax)
        ax.grid(True, color=GRID_C, lw=0.5)
        ax.set_axisbelow(True)
    fig.tight_layout()
    out = os.path.join(FIG, "fig_toy_hydraulics.svg")
    fig.savefig(out); fig.savefig(out.replace(".svg", ".png"))
    plt.close(fig)
    return out


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    # fig_toy_hydraulics is not in the default list: its SVG was edited by
    # hand in Inkscape, and regenerating it would overwrite those edits.
    # Name figures on the command line to build only those, e.g.
    #   python src/static/make_figures.py fig_4k fig_4l
    default = (fig_4l_corrected, fig_alpha_shape, fig_dose, fig_equal_force,
               fig_meshes, fig_pressure_partition, fig_4k, fig_4l)
    chosen = [globals()[n] for n in sys.argv[1:]] or default
    for fn in chosen:
        try:
            out = fn()
            print(f"wrote {out}" if out else f"skipped {fn.__name__} (no data)")
        except FileNotFoundError as e:
            print(f"skipped {fn.__name__}: {e}")
