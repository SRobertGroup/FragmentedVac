"""
Figures of the TZ-cell model.

In data/out/tz_cell/figures/ (Supplemental Figs S9-S11 are assembled from these):
  meshes         fused and tubulated TZ cells (70 % occupancy)
  hydraulics     apoplastic NaCl arrival (MECHA), turgor, Na+ and length
                 after a 75 mM step, fused vs tubulated            (S9)
  fem            deformed cells and FEM elongation (constant P, P(t)) with the
                 hydraulic-model length                            (S10)
  sweep          tubulated - fused length gain over NHX x SOS1, against the
                 growth rate, the Na+ loading rate and the share of SOS1
                 at the plasma membrane                            (S11)
  cross_section  the MECHA root cross-section and wall NaCl arrival
In data/out/figures/ (standalone panels, main Fig. 4k-l until all models moved
to the supplement):
  4k_tz          FEM at 6 h, wall coloured by growth stretch (now S10a)
  4l_tz          turgor, cytosolic Na+ and length change (same curves as
                 S9b-c and S10d)

Each name writes fig_tz_<name> (or fig_<name>) as .svg and .png.
Run (either WSL env; needs matplotlib and gmsh):
    bash src/wsl/run_mecha.sh src/tz_cell/make_figures.py [names...]
With no name, meshes, hydraulics, sweep and fem are drawn.
"""

import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation
import json

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(ROOT, "data", "out", "tz_cell")
FIG = os.path.join(OUT, "figures")
MESH = os.path.join(ROOT, "data", "in", "tz_cell")

# same identity colours as the manuscript figures (make_figures.py);
# identity is also carried by line style / labels, never colour alone
FUSED_C, TUB_C = "#00b3b3", "#f4788a"
INK, MUTED = "#222222", "#8a8a8a"
WALL_C, CYTO_C = "#9e9e9e", "#e8e4d8"
CYTO_LABEL = 2   # cytoplasm cells; boundary edges owned by them = tonoplast
plt.rcParams.update({"font.size": 8, "axes.titlesize": 8,
                     "axes.labelsize": 8, "legend.fontsize": 7,
                     "svg.fonttype": "none"})


def _style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(direction="out", length=3)
    ax.grid(False)


def _save(fig, name, dpi=None):
    os.makedirs(FIG, exist_ok=True)
    out = os.path.join(FIG, name + ".svg")
    fig.savefig(out, bbox_inches="tight", **({"dpi": dpi} if dpi else {}))
    fig.savefig(out.replace(".svg", ".png"), dpi=300, bbox_inches="tight")
    print("wrote", out)


def _tag(ax, s):
    ax.text(-0.16, 1.06, s, transform=ax.transAxes, fontweight="bold",
            fontsize=9, va="bottom")


# ------------------------------------------------------------------ meshes --
def read_msh(path):
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(path)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    idx = {t: i for i, t in enumerate(tags)}
    xy = xyz.reshape(-1, 3)[:, :2]
    tris, labs = [], []
    for dim, ptag in gmsh.model.getPhysicalGroups(2):
        for ent in gmsh.model.getEntitiesForPhysicalGroup(dim, ptag):
            _, _, en = gmsh.model.mesh.getElements(2, ent)
            for nodes in en:
                n = np.array([idx[k] for k in nodes]).reshape(-1, 3)
                tris.append(n)
                labs.append(np.full(len(n), ptag))
    gmsh.finalize()
    return xy, np.vstack(tris), np.concatenate(labs)


def fig_meshes(names=("fused", "tubulated_11", "tubulated_12", "tubulated_13")):
    geo = pd.read_csv(os.path.join(OUT, "geometry_summary.csv")).set_index("name")
    fig, axs = plt.subplots(1, len(names), figsize=(1.55 * len(names), 3.2))
    for ax, n in zip(axs, names):
        xy, tri, lab = read_msh(os.path.join(MESH, f"{n}.msh"))
        T = Triangulation(xy[:, 0], xy[:, 1], tri)
        colours = np.where(lab == 1, 0.0, 1.0)
        ax.tripcolor(T, facecolors=colours, cmap=matplotlib.colors.ListedColormap(
            [WALL_C, CYTO_C]), edgecolors="none", rasterized=True)
        ax.set_aspect("equal")
        ax.axis("off")
        g = geo.loc[n]
        title = "Fused" if n == "fused" else f"Tubulated ({n.split('_')[1]})"
        ax.set_title(f"{title}\ntonoplast {g.tonoplast_perimeter:.0f} µm",
                     fontsize=7)
    for ax in axs:
        ax.set_xlim(-0.3, 15.3)
        ax.set_ylim(-2.4, 30.3)
    axs[0].plot([0.5, 5.5], [-1.2, -1.2], color=INK, lw=1.5)
    axs[0].text(3.0, -1.6, "5 µm", ha="center", va="top", fontsize=7)
    fig.text(0.5, 0.02, "15 × 30 µm cell, 0.2 µm wall (grey), cytoplasm "
             "(beige), vacuole 70 % of the protoplast (white)", ha="center",
             fontsize=7, color=MUTED)
    _save(fig, "fig_tz_meshes")


# -------------------------------------------------------------- hydraulics --
def fig_hydraulics():
    apo = pd.read_csv(os.path.join(OUT, "apoplast_nacl.csv"))
    tc = pd.read_csv(os.path.join(OUT, "cell_osmo_timecourse.csv"))
    fig, axs = plt.subplots(2, 2, figsize=(6.6, 4.8))
    ax = axs[0, 0]
    for col, ls, lab in (("epidermis", "-", "epidermis"),
                         ("cortex", "--", "cortex"),
                         ("endodermis", ":", "endodermis")):
        ax.plot(apo.t_s, apo[col] * 75, ls, color=INK, lw=1.2, label=lab)
    ax.set_xlim(0, 60)
    ax.set_xlabel("Time after the step (s)")
    ax.set_ylabel("Apoplastic NaCl (mM)")
    ax.set_title("Root cross-section: NaCl in the cell walls")
    ax.legend(frameon=False, loc="lower right")
    _tag(ax, "a")

    pairs = (("fused", FUSED_C, "Fused"), ("tubulated_11", TUB_C, "Tubulated"))
    ax = axs[0, 1]
    for g, c, lab in pairs:
        for scen, ls in (("control", "--"), ("salt", "-")):
            s = tc[(tc.geometry == g) & (tc.scenario == scen)]
            ax.plot(s.t_h, s.P_MPa, ls, color=c, lw=1.4,
                    label=f"{lab}, {scen}")
    ax.axhline(0.3, color=MUTED, lw=0.8, ls=":")
    ax.text(1.12, 0.305, "yield turgor Y", ha="left", va="bottom",
            fontsize=6.5, color=MUTED)
    ax.axvline(1.0, color=MUTED, lw=0.6)
    ax.set_xlabel("Time (h); 75 mM NaCl at 1 h")
    ax.set_ylabel("Turgor (MPa)")
    ax.legend(frameon=False, loc="center right", bbox_to_anchor=(1.0, 0.68))
    _tag(ax, "b")

    ax = axs[1, 0]
    for g, c, lab in pairs:
        s = tc[(tc.geometry == g) & (tc.scenario == "salt")]
        ax.plot(s.t_h, s.cNaC_mM, "-", color=c, lw=1.4, label=f"{lab}, cytosol")
        ax.plot(s.t_h, s.cNaV_mM, "--", color=c, lw=1.4, label=f"{lab}, vacuole")
    ax.set_xlabel("Time (h)")
    ax.set_ylabel("Na⁺ (mM)")
    ax.legend(frameon=False, loc="upper left")
    _tag(ax, "c")

    ax = axs[1, 1]
    for g, c, lab in pairs:
        for scen, ls in (("control", "--"), ("salt", "-")):
            s = tc[(tc.geometry == g) & (tc.scenario == scen)]
            ax.plot(s.t_h, s.growth_h, ls, color=c, lw=1.4,
                    label=f"{lab}, {scen}")
    ends = {g: tc[(tc.geometry == g) & (tc.scenario == "salt")].L_um
            for g, _, _ in pairs}
    gain = 100 * (ends["tubulated_11"].iloc[-1] / ends["fused"].iloc[-1] - 1)
    ax.text(0.30, 0.55, f"length at 6 h, 75 mM:\ntubulated {gain:+.1f} % vs fused",
            transform=ax.transAxes, fontsize=6.5, color=INK)
    ax.set_xlabel("Time (h)")
    ax.set_ylabel("Relative growth rate (h⁻¹)")
    ax.set_title("Growth stops below Y, restarts with Na⁺ uptake")
    _tag(ax, "d")
    for a in axs.ravel():
        _style(a)
    fig.tight_layout()
    _save(fig, "fig_tz_hydraulics")


# ------------------------------------------------------------------- sweep --
def fig_sweep():
    sw = pd.read_csv(os.path.join(OUT, "cell_osmo_sweep.csv"))
    rer = pd.read_csv(os.path.join(OUT, "cell_osmo_rer.csv"))
    s = sw[sw.f_t == 100]
    M = s.pivot(index="nhx_ratio", columns="sos1_ratio", values="dL_rel_pct")
    load = pd.read_csv(os.path.join(OUT, "cell_osmo_load.csv"))
    loc = pd.read_csv(os.path.join(OUT, "cell_osmo_sos1loc.csv"))
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.6))
    axs = axs.ravel()
    ax = axs[0]
    vmax = max(1.0, float(np.nanmax(M.values)))
    im = ax.imshow(M.values, origin="lower", cmap="Blues", vmin=0, vmax=vmax,
                   aspect="auto")
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            v = M.values[i, j]
            txt = "0.0" if abs(v) < 0.05 else f"{v:.1f}"
            ax.text(j, i, txt, ha="center", va="center", fontsize=6.5,
                    color="white" if v > 0.6 * vmax else INK)
    # reference parameters (nhx_ratio = 1, sos1_ratio = 0.5)
    i0 = list(M.index).index(1.0)
    j0 = list(M.columns).index(0.5)
    ax.add_patch(matplotlib.patches.Rectangle((j0 - 0.5, i0 - 0.5), 1, 1,
                 fill=False, ec=INK, lw=1.2))
    ax.set_xticks(range(M.shape[1]), [f"{c:g}" for c in M.columns])
    ax.set_yticks(range(M.shape[0]), [f"{r:g}" for r in M.index])
    ax.set_xlabel("SOS1 capacity / initial Na⁺ influx")
    ax.set_ylabel("NHX capacity (fused) / influx")
    ax.set_title("Tubulated − fused length at 6 h (%)")
    cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03)
    cb.ax.tick_params(labelsize=6.5)
    cb.outline.set_visible(False)
    _tag(ax, "a")

    ax = axs[1]
    ax.plot(rer.RER_h, rer.dL_rel_pct, "-o", color=INK, ms=3.5, lw=1.2)
    for _, r in rer.iterrows():
        ax.annotate(f"{r.TZ_velocity_um_h:.0f} µm/h", (r.RER_h, r.dL_rel_pct),
                    textcoords="offset points", xytext=(4, -9), fontsize=6,
                    color=MUTED)
    ax.set_xlabel("Relative elongation rate at P₀ (h⁻¹)\n"
                  "labels: RER × 200 µm TZ")
    ax.set_ylabel("Tubulated − fused (%)")
    ax.set_title("Sensitivity to the growth rate")
    ax.set_ylim(0, None)
    _style(ax)
    _tag(ax, "b")

    # (c) time to regain the yield turgor against the Na+ loading rate
    ax = axs[2]
    for (ks, kn), ls, mk, lab in (((10.0, 10.0), "-", "o", "Km 10 mM (reference)"),
                                  ((22.8, 42.0), (0, (4, 1.6)), "s",
                                   "Km 23 (SOS1), 42 mM (NHX)")):
        q = load[(load.K_sos == ks) & (load.K_nhx == kn)].dropna(
            subset=["t_recover_Y_h_fused"])
        ax.plot(q.na_load_mM_h, q.t_recover_Y_h_fused, ls=ls, marker=mk,
                color=FUSED_C, ms=3.5, lw=1.3)
        ax.plot(q.na_load_mM_h, q.t_recover_Y_h_tub, ls=ls, marker=mk,
                color=TUB_C, ms=3.5, lw=1.3)
        last = q.iloc[-1]
        ax.annotate(f"×{last.t_recover_ratio:.2f}",
                    (last.na_load_mM_h, last.t_recover_Y_h_tub),
                    textcoords="offset points", xytext=(5, -6 if ks == 10 else 4),
                    fontsize=6, color=INK)
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], color=FUSED_C, lw=1.3, label="Fused"),
                       Line2D([], [], color=TUB_C, lw=1.3, label="Tubulated"),
                       Line2D([], [], color=INK, lw=1.0, marker="o", ms=3,
                              label="Km 10 mM"),
                       Line2D([], [], color=INK, lw=1.0, ls=(0, (4, 1.6)),
                              marker="s", ms=3, label="Km 23 / 42 mM")],
              frameon=False, fontsize=6, loc="upper right")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(7, 220)
    ax.set_ylim(0.25, 6)
    ax.set_xticks([10, 30, 100], ["10", "30", "100"])
    ax.set_yticks([0.3, 1, 3], ["0.3", "1", "3"])
    ax.minorticks_off()
    ax.set_xlabel("Initial Na⁺ influx at 75 mM (mM h⁻¹)")
    ax.set_ylabel("Time to regain yield turgor (h)")
    ax.set_title("Sensitivity to Na⁺ loading")
    _style(ax)
    _tag(ax, "c")

    # (d) share of SOS1 at the plasma membrane (the rest sequesters Na+ into
    # the vacuole from tonoplast / prevacuoles; Ramakrishna et al. 2025)
    ax = axs[3]
    for sos, ls, mk, lab in ((0.5, "-", "o", "SOS1 = 0.5 × influx (reference)"),
                             (1.0, (0, (4, 1.6)), "s", "SOS1 = 1 × influx")):
        q = loc[loc.sos1_ratio == sos].sort_values("sos1_pm_frac")
        ax.plot(100 * q.sos1_pm_frac, q.dL_rel_pct, ls=ls, marker=mk, color=INK,
                ms=3.5, lw=1.2, label=lab)
    ref = loc[(loc.sos1_ratio == 0.5) & (loc.sos1_pm_frac == 1.0)].iloc[0]
    ax.plot(100, ref.dL_rel_pct, "o", ms=8, mfc="none", mec=INK, mew=1.0)
    ax.annotate("reference", (100, ref.dL_rel_pct), textcoords="offset points",
                xytext=(-8, 8), ha="right", fontsize=6, color=MUTED)
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    ax.set_xlim(-4, 104)
    ax.set_ylim(-0.2, 4.2)
    ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("SOS1 at the plasma membrane (% of capacity)\n"
                  "rest on tonoplast / prevacuoles")
    ax.set_ylabel("Tubulated − fused (%)")
    ax.set_title("Sensitivity to SOS1 location")
    _style(ax)
    _tag(ax, "d")
    fig.tight_layout()
    _save(fig, "fig_tz_sweep")


# --------------------------------------------------------------------- FEM --
def _fem_frames(prefix):
    import glob
    fs = sorted(glob.glob(os.path.join(OUT, f"{prefix}_*.csv")))
    return pd.concat([pd.read_csv(f) for f in fs]) if fs else None


def fig_fem():
    """Supplemental Fig. S10: (a) deformed cells, (b) constant turgor,
    (c) turgor-driven length, (d) length change since NaCl."""
    const = _fem_frames("growth_fem_constant")
    pt = _fem_frames("growth_fem_pt")
    tc = pd.read_csv(os.path.join(OUT, "cell_osmo_timecourse.csv"))
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 7.0),
                            gridspec_kw={"height_ratios": [1.45, 1]})
    axs = axs.ravel()
    _draw_cells(fig, axs[0])
    axs[0].text(0.0, 1.03, "a", transform=axs[0].transAxes, fontweight="bold",
                fontsize=9, va="bottom")
    TUB = ("tubulated_11", "tubulated_12")

    ax = axs[1]
    for n, c, mk, lw in (("fused", FUSED_C, "o", 2.6), ("tubulated_11", TUB_C, "s", 1.2),
                         ("tubulated_12", TUB_C, "^", 1.2)):
        s = const[const.name == n]
        ax.plot(s.t_h, s.length_um, "-", color=c, lw=lw, marker=mk,
                markevery=15, ms=3.5, label=n.replace("_", " "))
    a = const[const.name == "fused"].set_index("t_h").length_um
    b = const[const.name == "tubulated_11"].set_index("t_h").length_um
    d = float((b - a).abs().max())
    ax.text(0.97, 0.05, f"max |difference| = {d:.3f} µm", transform=ax.transAxes,
            ha="right", va="bottom", fontsize=6.5, color=INK)
    ax.set_xlabel("Time (h)")
    ax.set_ylabel("Cell length (µm)")
    ax.set_title("Constant turgor 0.5 MPa", fontsize=8)
    ax.legend(frameon=False, loc="upper left", fontsize=6.5)
    _tag(ax, "b")

    ax = axs[2]
    for n, c, lab in (("fused", FUSED_C, "Fused"), ("tubulated_11", TUB_C, "Tubulated")):
        for scen, ls in (("control", "--"), ("salt", "-")):
            s = pt[(pt.name == n) & (pt.series == scen)]
            ax.plot(s.t_h, s.length_um, ls, color=c, lw=1.4,
                    label=f"{lab}, {'no salt' if scen == 'control' else '75 mM'}")
    ax.axvline(1.0, ymax=0.45, color=MUTED, lw=0.6)
    ax.text(1.08, 0.03, "NaCl", transform=ax.get_xaxis_transform(), fontsize=6.5,
            color=MUTED, va="bottom")
    ax.set_xlabel("Time (h)")
    ax.set_ylabel("Cell length (µm)")
    ax.set_title("FEM driven by turgor P(t)", fontsize=8)
    ax.legend(frameon=False, loc="upper left", fontsize=6.5)
    _tag(ax, "c")

    ax = axs[3]
    for n, c, lab in (("fused", FUSED_C, "Fused"), ("tubulated_11", TUB_C, "Tubulated")):
        s = pt[(pt.name == n) & (pt.series == "salt")]
        s = s[s.t_h >= 1.0 - 1e-9]
        L1 = s.length_um.iloc[0]
        ax.plot(s.t_h, 100 * (s.length_um / L1 - 1), "-", color=c, lw=1.6, label=f"{lab}, FEM")
        h = tc[(tc.geometry == n) & (tc.scenario == "salt")]
        h = h[h.t_h >= 1.0 - 1e-9]
        ax.plot(h.t_h, 100 * (h.L_um / h.L_um.iloc[0] - 1), ":", color=c, lw=1.2,
                label=f"{lab}, hydraulic")
        ax.annotate(f"{100 * (s.length_um.iloc[-1] / L1 - 1):+.1f} %",
                    (s.t_h.iloc[-1], 100 * (s.length_um.iloc[-1] / L1 - 1)),
                    xytext=(3, 0), textcoords="offset points", fontsize=6.5,
                    va="center", color=INK)
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_xlim(1, 6.9)
    ax.set_xlabel("Time (h)")
    ax.set_ylabel("Length change since NaCl (%)")
    ax.set_title("After 75 mM NaCl", fontsize=8)
    ax.legend(frameon=False, loc="center left", bbox_to_anchor=(0.0, 0.64), fontsize=6)
    _tag(ax, "d")
    for a_ in axs[1:]:
        _style(a_)
    fig.tight_layout(w_pad=1.5)
    _save(fig, "fig_tz_fem", dpi=600)


# --------------------------------------------- deformed cells, summary panels ---
MAIN_FIG = os.path.join(ROOT, "data", "out", "figures")


def _edges(cells, labels):
    """Boundary edges (outer outline + tonoplast) and wall/cytoplasm edges."""
    from collections import defaultdict
    owner = defaultdict(list)
    for k, (a, b, c) in enumerate(cells):
        for e in ((a, b), (b, c), (c, a)):
            owner[tuple(sorted(e))].append(k)
    bnd, iface = [], []
    for e, ks in owner.items():
        if len(ks) == 1:
            bnd.append((e, labels[ks[0]]))
        elif labels[ks[0]] != labels[ks[1]]:
            iface.append(e)
    return bnd, np.array(iface)


def _draw_cells(fig, ax):
    """Fused and tubulated cells in the FEM at 6 h (5 h after 75 mM NaCl), mesh warped by the
    displacement (true scale). Wall coloured by its axial growth stretch
    Fg_yy (inferno), cytoplasm light grey, vacuole white; dashed line: initial
    top of the cell (30 µm)."""
    from matplotlib.colors import Normalize
    cells = (("fused", "Fused"), ("tubulated_11", "Tubulated"))
    norm = Normalize(1.0, 1.25)
    cmap = plt.get_cmap("inferno")
    gap, L0 = 5.0, 30.0
    tops = {}
    for k, (n, title) in enumerate(cells):
        z = np.load(os.path.join(OUT, f"growth_fields_{n}_salt.npz"))
        x0 = k * (15.0 + gap)
        lab, tri = z["labels"], z["cells"]
        xy = z["xy"] + z["t6.00_u"] + np.array([x0, 0.0])
        wall = lab == 1
        Tw = Triangulation(xy[:, 0], xy[:, 1], tri, mask=~wall)
        Tc = Triangulation(xy[:, 0], xy[:, 1], tri, mask=wall)
        ax.tripcolor(Tc, facecolors=np.zeros(len(tri)), cmap=matplotlib.colors.ListedColormap(["#d4d4d4"]),
                     edgecolors="none", rasterized=True)
        ax.tripcolor(Tw, facecolors=z["t6.00_gyy"], cmap=cmap, norm=norm,
                     edgecolors="face", linewidth=0.05, rasterized=True)
        ax.plot([x0 - 0.6, x0 + 15.6], [L0, L0], color=INK, lw=0.7,
                ls=(0, (3, 2)), zorder=4)
        tops[n] = float(xy[:, 1].max())
        # cell length = mean height of the top face, as in growth_fem.py
        length = pd.read_csv(os.path.join(
            OUT, f"growth_fem_pt_{n}_salt.csv")).length_um.iloc[-1]
        ax.text(x0 + 7.5, tops[n] + 0.7, f"{title}\n{length:.1f} µm",
                ha="center", va="bottom", fontsize=7, color=INK, linespacing=1.3)
    ax.text(2 * 15 + gap + 0.9, L0, "initial\nlength", ha="left", va="center",
            fontsize=6, color=MUTED, linespacing=1.1)
    ax.plot([0.0, 5.0], [-2.0, -2.0], color=INK, lw=1.2, solid_capstyle="butt")
    ax.text(2.5, -2.4, "5 µm", ha="center", va="top", fontsize=6.5, color=INK)
    ax.set_xlim(-1, 2 * 15 + gap + 4.5)
    ax.set_ylim(-4.5, max(tops.values()) + 5.0)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title("6 h (5 h after 75 mM NaCl)", fontsize=7.5, color=INK, pad=2)
    cax = ax.inset_axes([0.45, 0.012, 0.42, 0.022])
    cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap),
                      cax=cax, orientation="horizontal",
                      ticks=[1.0, 1.05, 1.1, 1.15, 1.2, 1.25])
    cb.outline.set_linewidth(0.4)
    cb.ax.tick_params(labelsize=6, length=2, width=0.4)
    cb.set_label("Wall axial growth stretch $F_{g,yy}$", fontsize=6.5, labelpad=2)
    return tops


def fig_4k_tz():
    """The deformed cells alone (panel a of Supplemental Fig. S10). It was
    main Fig. 4k until all models moved to the supplement."""
    fig, ax = plt.subplots(figsize=(3.4, 4.2))
    tops = _draw_cells(fig, ax)
    os.makedirs(MAIN_FIG, exist_ok=True)
    out = os.path.join(MAIN_FIG, "fig_4k_tz.svg")
    fig.savefig(out, bbox_inches="tight", dpi=600)
    fig.savefig(out.replace(".svg", ".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("wrote", out, {k: round(v, 3) for k, v in tops.items()})


def fig_4l_tz():
    """Turgor, cytosolic Na+ (hydraulic model) and length change
    since NaCl (FEM driven by that turgor), fused vs tubulated."""
    tc = pd.read_csv(os.path.join(OUT, "cell_osmo_timecourse.csv"))
    pt = _fem_frames("growth_fem_pt")
    p = json.load(open(os.path.join(OUT, "calibration.json")))
    fig, axs = plt.subplots(3, 1, figsize=(3.4, 4.2), sharex=True,
                            gridspec_kw=dict(hspace=0.18))
    series = (("fused", "Fused", FUSED_C, "-"),
              ("tubulated_11", "Tubulated", TUB_C, (0, (4, 1.6))))
    for n, lab, col, ls in series:
        h = tc[(tc.geometry == n) & (tc.scenario == "salt")]
        axs[0].plot(h.t_h, h.P_MPa, color=col, ls=ls, lw=1.5, label=lab)
        axs[1].plot(h.t_h, h.cNaC_mM, color=col, ls=ls, lw=1.5)
        s = pt[(pt.name == n) & (pt.series == "salt")]
        s = s[s.t_h >= 1.0 - 1e-9]
        y = 100 * (s.length_um / s.length_um.iloc[0] - 1)
        axs[2].plot(s.t_h, y, color=col, ls=ls, lw=1.5)
        axs[2].annotate(f"{y.iloc[-1]:+.1f} %", (s.t_h.iloc[-1], y.iloc[-1]),
                        xytext=(3, 0), textcoords="offset points",
                        fontsize=6.5, va="center", color=INK)
    axs[0].axhline(p["Y"], color=MUTED, lw=0.6, ls=(0, (1, 1.5)))
    axs[0].text(0.05, p["Y"] + 0.012, "yield threshold", fontsize=6,
                color=MUTED, va="bottom")
    axs[0].set_ylabel("Turgor (MPa)")
    axs[0].set_ylim(0, 0.55)
    axs[0].legend(frameon=False, loc="lower right", fontsize=6.5)
    axs[1].set_ylabel("Cytosolic Na⁺ (mM)")
    axs[2].set_ylabel("Length change\nsince NaCl (%)")
    axs[2].axhline(0, color=MUTED, lw=0.6)
    axs[2].set_xlabel("Time (h)")
    axs[2].set_xlim(0, 6.8)
    axs[2].set_xticks(range(7))
    for a in axs:
        _style(a)
        a.axvline(1.0, color=MUTED, lw=0.6)
    axs[0].text(1.06, 0.53, "75 mM NaCl", fontsize=6, color=MUTED, va="top")
    for a in axs[:2]:
        a.tick_params(labelbottom=False)
    fig.align_ylabels(axs)
    out = os.path.join(MAIN_FIG, "fig_4l_tz.svg")
    fig.savefig(out, bbox_inches="tight")
    fig.savefig(out.replace(".svg", ".png"), dpi=300, bbox_inches="tight")
    plt.close(fig)
    print("wrote", out)


# ------------------------------------------------- MECHA root cross-section --
MECHA_DIR = os.environ.get("MECHA_DIR") or os.path.abspath(
    os.path.join(ROOT, "..", "..", "HydroNeedle", "MECHA-dev"))   # as apoplast_nacl.py
MECHA_XML = os.path.join(MECHA_DIR, "tutorials", "inputs", "Arabidopsis.xml")
IM_SCALE = 0.16            # µm per pixel, as in apoplast_nacl.py


def _read_cellset(path):
    """Cell polygons (µm), cell groups and soil-contact walls of a CellSet XML."""
    import xml.etree.ElementTree as ET
    root = ET.parse(path).getroot()
    walls = {int(w.get("id")): np.array([[float(p.get("x")), float(p.get("y"))]
                                         for p in w.iter("point")]) * IM_SCALE
             for w in root.find("walls").iter("wall")}
    names = {int(g.get("id")): g.get("name") for g in root.iter("group")}
    cells, owners = [], {}
    for c in root.find("cells").iter("cell"):
        wids = [int(w.get("id")) for w in c.iter("wall")]
        for w in wids:
            owners[w] = owners.get(w, 0) + 1
        segs = [walls[w].copy() for w in wids]
        poly = segs.pop(0)
        while segs:                      # chain walls end to end
            end = poly[-1]
            d = [min(np.hypot(*(s[0] - end)), np.hypot(*(s[-1] - end)))
                 for s in segs]
            s = segs.pop(int(np.argmin(d)))
            if np.hypot(*(s[-1] - end)) < np.hypot(*(s[0] - end)):
                s = s[::-1]
            poly = np.vstack([poly, s[1:]])
        cells.append((int(c.get("group")), poly))
    soil = [walls[w] for w, n in owners.items() if n == 1]
    return cells, soil, names


def fig_cross_section():
    from matplotlib.patches import Polygon
    cells, soil, names = _read_cellset(MECHA_XML)
    apo = pd.read_csv(os.path.join(OUT, "apoplast_nacl.csv"))
    # tissue fills: cortex (the wall concentration fed to the cell model) is
    # the only coloured tissue; the others are graded neutrals, labelled
    fill = {2: "#d9d9d9", 4: FUSED_C, 3: "#a8a8a8", 16: "#c4c4c4",
            5: "#ececec", 11: "#ececec", 12: "#ececec", 13: "#ececec"}
    fig, (a0, a1) = plt.subplots(1, 2, figsize=(7.0, 3.1),
                                 gridspec_kw={"width_ratios": [1.15, 1]})
    for g, poly in cells:
        a0.add_patch(Polygon(poly, closed=True, fc=fill.get(g, "#ececec"),
                             ec="white", lw=0.6,
                             alpha=0.55 if g == 4 else 1.0))
    for s in soil:
        a0.plot(s[:, 0], s[:, 1], color="#1f4e8c", lw=1.6,
                solid_capstyle="round")
    allxy = np.vstack([p for _, p in cells])
    cx, cy = allxy.mean(0)
    a0.set_xlim(allxy[:, 0].min() - 4, allxy[:, 0].max() + 4)
    a0.set_ylim(allxy[:, 1].max() + 4, allxy[:, 1].min() - 4)   # image axes
    a0.set_aspect("equal")
    a0.axis("off")
    # direct labels: one cell per tissue along the ray to the right of the
    # centre, labels stacked outer (top) to inner (bottom) so leaders fan out
    lab = [(2, "epidermis"), (4, "cortex"), (3, "endodermis"),
           (16, "pericycle"), (5, "stele")]
    pts = []
    for g, txt in lab:
        cen = np.array([p.mean(0) for gg, p in cells if gg == g])
        ang = np.abs(np.arctan2(cen[:, 1] - cy, cen[:, 0] - cx))
        xy = cen[np.argmin(ang)] if g != 5 else \
            cen[np.argmin(np.hypot(*(cen - [cx, cy]).T))]
        pts.append((xy, txt))
    pts.sort(key=lambda q: q[0][1])        # label slots follow point height
    for i, (xy, txt) in enumerate(pts):
        a0.plot(*xy, "o", ms=2, color=INK)
        a0.annotate(txt, xy, xytext=(allxy[:, 0].max() + 12,
                                     cy + (i - 2) * 24),
                    fontsize=7, color=INK, va="center",
                    arrowprops=dict(arrowstyle="-", lw=0.5, color=MUTED,
                                    shrinkA=0, shrinkB=1))
    x0, y0 = allxy[:, 0].min(), allxy[:, 1].max() + 2
    a0.plot([x0, x0 + 20], [y0, y0], color=INK, lw=1.5)
    a0.text(x0 + 10, y0 + 2, "20 µm", ha="center", va="top", fontsize=7)
    a0.text(0.0, 1.02, "Root surface (blue): 75 mM NaCl from t = 0",
            transform=a0.transAxes, fontsize=7, color="#1f4e8c")
    a0.set_title("Arabidopsis root cross-section", fontsize=8,
                 loc="left", pad=14)
    _tag(a0, "a")

    t = apo.t_s.values
    for k, ls, col, txt in [("epidermis", (0, (4, 2)), INK, "epidermis"),
                            ("cortex", "-", FUSED_C, "cortex (cell model)"),
                            ("endodermis", (0, (1, 1.5)), INK, "endodermis")]:
        a1.plot(t[1:], 75 * apo[k].values[1:], color=col, ls=ls, lw=1.6,
                label=txt)
    a1.set_xscale("log")
    a1.set_xlim(0.1, 3600)
    a1.set_ylim(0, 80)
    a1.set_xticks([0.1, 1, 10, 60, 600, 3600])
    a1.set_xticklabels(["0.1 s", "1 s", "10 s", "1 min", "10 min", "1 h"])
    a1.set_xlabel("Time after NaCl at the root surface")
    a1.set_ylabel("NaCl in cell walls (mM)")
    a1.legend(frameon=False, loc="upper left", fontsize=6.5)
    _style(a1)
    _tag(a1, "b")
    fig.tight_layout()
    _save(fig, "fig_tz_cross_section")
    plt.close(fig)
    print(f"{len(cells)} cells; groups:",
          {names.get(g, g): sum(1 for gg, _ in cells if gg == g)
           for g in sorted({g for g, _ in cells})},
          f"; diameter ≈ {np.ptp(allxy[:, 0]):.0f} × {np.ptp(allxy[:, 1]):.0f} µm")


if __name__ == "__main__":
    which = sys.argv[1:] or ["meshes", "hydraulics", "sweep", "fem"]
    for w in which:
        globals()[f"fig_{w}"]()
