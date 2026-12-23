"""
NaCl arrival in the root apoplast after a step at the soil surface (MECHA).

Manuscript model input (round 3, Supplemental Fig. S9a). Time-stepped solute transport (openalea.mecha SoluteTransport,
implicit Euler, theta = 1) on MECHA's Arabidopsis cross-section
(tutorials/inputs/Arabidopsis.xml, elongation-zone maturity, no Casparian
band), as in MECHA tutorial 04. Soil-contact wall/junction nodes are held at
c = 1 (= 75 mM) from t = 0. Membranes and plasmodesmata carry no solute here:
the uptake into the cell is done by the single-cell model (cell_osmo.py),
which takes c_wall(t) of one tissue from this run.

Na+ wall diffusivity: D_Na (1.33e-9 m2/s, free solution) x 0.2 (wall
tortuosity factor), the values of ReverseRanathunge2003 diffusion.py
[verify]. Advection by the water flow of MECHA's default scenario.

Run (MECHA env):  bash src/wsl/run_mecha.sh src/tz_cell/apoplast_nacl.py
Writes data/out/tz_cell/apoplast_nacl.csv and apoplast_nacl_tau.csv.
"""

import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT_DIR = os.path.join(ROOT, "data", "out", "tz_cell")
# MECHA source checkout (for its Arabidopsis cross-section). Set MECHA_DIR to
# override the default sibling-repository location.
MECHA_DIR = os.environ.get("MECHA_DIR") or os.path.abspath(
    os.path.join(ROOT, "..", "..", "HydroNeedle", "MECHA-dev"))
ARABIDOPSIS = os.path.join(MECHA_DIR, "tutorials", "inputs", "Arabidopsis.xml")

from openalea.mecha import (Mecha, InData, SoluteTransport,      # noqa: E402
                            ScenarioBuilder)

M2S_TO_CM2D = 1.0e4 * 86400.0
D_NA = 1.33e-9 * M2S_TO_CM2D          # cm2/d
WALL_D_FACTOR = 0.2
S_PER_DAY = 86400.0


def tissue_wall_nodes(mecha, cells):
    """Wall/junction nodes in membrane contact with the given cells."""
    g = mecha.network.graph
    nwj = mecha.network.n_wall_junction
    nodes = set()
    for c in cells:
        for nb in g.neighbors(nwj + c.cell_id):
            if nb < nwj:
                nodes.add(nb)
    return sorted(nodes)


def main(t_end_s=3600.0):
    os.makedirs(OUT_DIR, exist_ok=True)
    data = InData(cellset_file=ARABIDOPSIS)
    data.geometry.set_maturity_stages([0], height=[200.0])
    data.geometry.im_scale = 0.16   # um per pixel of the segmented image
    mecha = Mecha(data)
    mecha.water_flux(verbose=False)

    net = mecha.network
    n_total = net.graph.number_of_nodes()
    soil = list(net.border_walls) + list(net.border_junction)
    cm = net.cell_manager

    # tissues; the cortex is split into its outer and inner half by radius
    cx, cy = ScenarioBuilder.root_center(mecha)
    cortex = list(cm.cortex)
    rad = np.array([np.hypot(c.x - cx, c.y - cy) for c in cortex])
    med = np.median(rad)
    tissues = {
        "epidermis": list(cm.epidermis),
        "cortex": cortex,
        "cortex_outer": [c for c, r in zip(cortex, rad) if r >= med],
        "cortex_inner": [c for c, r in zip(cortex, rad) if r < med],
        "endodermis": list(cm.get_by_cgroup(3)),
    }
    probes = {k: tissue_wall_nodes(mecha, v) for k, v in tissues.items() if v}
    for k, v in probes.items():
        print(f"{k:13s} cells={len(tissues[k]):3d}  wall nodes={len(v)}",
              flush=True)
    print(f"soil-contact nodes: {len(soil)}", flush=True)

    diffusion = {"apo_wall": D_NA * WALL_D_FACTOR, "plasmodesmata": 0.0,
                 "membrane": 0.0}
    cap = {"dt": None, "C_wall": mecha.boundary.water_fraction_apo,
           "C_cell": mecha.boundary.water_fraction_sym}
    st = SoluteTransport(mecha, diffusion, cap, mode="full",
                         reaction_params={"k_deg": 0.0})
    bc = {n: 1.0 for n in soil}
    rhs = np.zeros(n_total)

    c = np.zeros(n_total)
    t, dt = 0.0, 0.05            # s; geometric time steps
    rows = [dict(t_s=0.0, **{k: 0.0 for k in probes})]
    while t < t_end_s:
        dt_now = min(dt, t_end_s - t)
        st.capacitance_params["dt"] = dt_now / S_PER_DAY
        c = st.solve(h=0, i_maturity=0, i_scenario=0, rhs=rhs,
                     boundary_conditions=bc, c_prev=c, theta=1.0,
                     operators="T")
        t += dt_now
        if not np.all(np.isfinite(c)):
            raise RuntimeError(f"non-finite concentrations at t={t} s")
        rows.append(dict(t_s=t, **{k: float(np.mean(c[v]))
                                   for k, v in probes.items()}))
        dt = min(dt * 1.08, 20.0)
    d = pd.DataFrame(rows)
    d.to_csv(os.path.join(OUT_DIR, "apoplast_nacl.csv"), index=False)

    taus = []
    for k in probes:
        def t_at(level):
            hit = d[d[k] >= level]
            return float(hit.t_s.iloc[0]) if len(hit) else np.nan
        taus.append(dict(tissue=k, t50_s=t_at(0.5), t63_s=t_at(1 - np.exp(-1)),
                         t95_s=t_at(0.95), c_end=float(d[k].iloc[-1])))
    tau = pd.DataFrame(taus)
    tau.to_csv(os.path.join(OUT_DIR, "apoplast_nacl_tau.csv"), index=False)
    print(tau.to_string(index=False))
    print("D_wall (cm2/d) =", D_NA * WALL_D_FACTOR)


if __name__ == "__main__":
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 3600.0)
