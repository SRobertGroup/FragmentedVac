"""
Realistic root transition-zone cell: fused vs tubulated vacuole.

Manuscript model geometry (round 3, Supplemental Fig. S10a). A 2D section of a root cell,
15 x 30 um outside (long axis = y = root axis), wall 0.2 um, protoplast a
rounded rectangle (corner 1 um). The vacuole fills 70 % of the protoplast.

  fused     : one rounded rectangle, centred, uniform cytoplasm margin
  tubulated : a tubule network: a random spanning tree on a 6 x 12 lattice
              (a random 'maze'), drawn as tubules of width w with rounded
              ends and junctions. w is set so the vacuole fills 70 %. A tree
              has no loops, so the cytoplasm stays connected in 2D.

Mesh labels: 1 = wall, 2 = cytoplasm. Vacuoles are holes. Same gmsh/OCC
pattern as src/function/mesh_builder.py, whose defaults are untouched.

Run (FEniCS env):  bash src/wsl/run_fenics.sh src/tz_cell/tz_geometry.py
Writes data/in/tz_cell/<name>.msh and data/out/tz_cell/geometry_summary.csv.
"""

from dataclasses import dataclass, asdict
import math
import os
import sys

import gmsh
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MESH_DIR = os.path.join(ROOT, "data", "in", "tz_cell")
OUT_DIR = os.path.join(ROOT, "data", "out", "tz_cell")

WALL_LABEL, CYTO_LABEL = 1, 2
OCCUPANCY = 0.70


@dataclass(frozen=True)
class CellBox:
    width: float = 15.0      # outer, um (x)
    length: float = 30.0     # outer, um (y, root axis)
    wall: float = 0.2        # um
    corner: float = 1.0      # protoplast corner radius, um

    @property
    def inner(self):
        """x0, y0, w, h of the protoplast."""
        t = self.wall
        return t, t, self.width - 2 * t, self.length - 2 * t

    @property
    def protoplast_area(self):
        _, _, w, h = self.inner
        return w * h - (4 - math.pi) * self.corner ** 2


BOX = CellBox()


# ---------------------------------------------------------------- vacuoles --
def fused_rect(margin, corner=2.0, box=BOX):
    """Rounded rectangle centred in the protoplast, `margin` from its edge."""
    x0, y0, w, h = box.inner
    return dict(kind="rect", x=x0 + margin, y=y0 + margin,
                w=w - 2 * margin, h=h - 2 * margin,
                r=min(corner, 0.45 * (w - 2 * margin)))


def fused_area(margin, corner=2.0, box=BOX):
    v = fused_rect(margin, corner, box)
    return v["w"] * v["h"] - (4 - math.pi) * v["r"] ** 2


def fused_margin(target, corner=2.0, box=BOX):
    lo, hi = 0.05, 0.45 * box.inner[2]
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if fused_area(mid, corner, box) > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def lattice_nodes(nx, ny, box=BOX):
    """Rectangular lattice of tubule nodes filling the protoplast, half a
    spacing from its edge. The four corner nodes are dropped: the protoplast
    corners are rounded, so a tubule there would cut through the wall."""
    x0, y0, w, h = box.inner
    sx, sy = w / nx, h / ny
    pts, keep = [], []
    for j in range(ny):
        for i in range(nx):
            corner = i in (0, nx - 1) and j in (0, ny - 1)
            if not corner:
                pts.append((x0 + (i + 0.5) * sx, y0 + (j + 0.5) * sy))
    return np.array(pts, float), sx, sy


def random_spanning_tree(pts, spacing, rng):
    """Random spanning tree on the 4-neighbour lattice graph (Kruskal on
    random weights): a random 'maze'. No loops, so the cytoplasm complement
    stays connected in 2D."""
    n = len(pts)
    d = np.linalg.norm(pts[:, None] - pts[None], axis=-1)
    cand = [(i, j) for i in range(n) for j in range(i + 1, n)
            if d[i, j] < 1.05 * spacing]
    order = rng.permutation(len(cand))
    parent = list(range(n))

    def find(a):
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a
    edges = []
    for k in order:
        i, j = cand[k]
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[ri] = rj
            edges.append((i, j))
    if len(edges) != n - 1:
        raise RuntimeError("lattice graph is not connected")
    return edges


def tubulated(seed, nx=6, ny=12, box=BOX):
    """Tubule network: lattice nodes + a random spanning tree. The tubule
    width is set later by area matching (node disks have radius w/2, so the
    tubules have rounded ends and junctions)."""
    rng = np.random.default_rng(seed)
    pts, sx, sy = lattice_nodes(nx, ny, box)
    edges = random_spanning_tree(pts, max(sx, sy), rng)
    return dict(kind="tree", pts=pts, edges=edges, spacing=min(sx, sy),
                seed=seed)


MIN_GAP = 0.25  # um of cytoplasm between non-adjacent tubules / to the wall


def tree_ok(vac, width, min_gap=MIN_GAP, box=BOX):
    """Parallel tubules on a lattice of spacing s are s - w apart, and the
    outer tubules (s - w)/2 from the protoplast edge."""
    return vac["spacing"] - width >= 2 * min_gap - 1e-9


# ------------------------------------------------------------------ gmsh ----
def _occ_vacuole(occ, vac, radius=None):
    if vac["kind"] == "rect":
        return [(2, occ.addRectangle(vac["x"], vac["y"], 0, vac["w"], vac["h"],
                                     roundedRadius=vac["r"]))]
    # `radius` here is the tubule width w; node disks have radius w/2
    tw = radius
    tags = [occ.addDisk(x, y, 0, tw / 2, tw / 2) for x, y in vac["pts"]]
    for i, j in vac["edges"]:
        (xa, ya), (xb, yb) = vac["pts"][i], vac["pts"][j]
        L = math.hypot(xb - xa, yb - ya)
        t = occ.addRectangle(0.0, -tw / 2, 0, L, tw)
        occ.rotate([(2, t)], 0, 0, 0, 0, 0, 1, math.atan2(yb - ya, xb - xa))
        occ.translate([(2, t)], xa, ya, 0)
        tags.append(t)
    occ.synchronize()
    out, _ = occ.fuse([(2, tags[0])], [(2, t) for t in tags[1:]])
    return out


def _session():
    try:
        if gmsh.isInitialized():
            gmsh.finalize()
    except Exception:
        pass
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)


def vacuole_geometry(vac, radius=None, box=BOX):
    """Area and perimeter of the vacuole from the CAD model (no meshing)."""
    _session()
    try:
        gmsh.model.add("probe")
        occ = gmsh.model.occ
        v = _occ_vacuole(occ, vac, radius)
        occ.synchronize()
        area = sum(occ.getMass(2, t) for _, t in v)
        bnd = gmsh.model.getBoundary(v, oriented=False)
        perim = sum(occ.getMass(1, abs(t)) for _, t in bnd)
        return area, perim, len(v)
    finally:
        gmsh.finalize()


def match_width(vac, target, box=BOX):
    """Bisect the tubule width to hit `target` vacuolar area."""
    lo, hi = 0.2 * vac["spacing"], vac["spacing"] - 2 * MIN_GAP
    a_hi = vacuole_geometry(vac, hi, box)[0]
    if a_hi < target:
        raise RuntimeError(f"cannot reach target area ({a_hi:.1f} < {target:.1f})")
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if vacuole_geometry(vac, mid, box)[0] < target:
            lo = mid
        else:
            hi = mid
    r = 0.5 * (lo + hi)
    if not tree_ok(vac, r, box=box):
        raise RuntimeError("area-matched width violates the gap constraint")
    return r


def build_mesh(path, vac, radius=None, box=BOX, h_fine=0.08, h_coarse=0.6,
               verbose=False):
    """Mesh wall (1) + cytoplasm (2), vacuole as a hole. Returns n_triangles."""
    _session()
    try:
        gmsh.option.setNumber("General.Terminal", 1 if verbose else 0)
        gmsh.model.add("tz_cell")
        occ = gmsh.model.occ
        x0, y0, w, h = box.inner
        outer = occ.addRectangle(0, 0, 0, box.width, box.length)
        inner = occ.addRectangle(x0, y0, 0, w, h, roundedRadius=box.corner)
        vac_e = _occ_vacuole(occ, vac, radius)
        occ.synchronize()
        wall, _ = occ.cut([(2, outer)], occ.copy([(2, inner)]))
        cyto, _ = occ.cut([(2, inner)], vac_e)
        occ.synchronize()
        frag, fmap = occ.fragment(wall + cyto, [])
        occ.synchronize()
        groups = {WALL_LABEL: [], CYTO_LABEL: []}
        for lab, children in zip([WALL_LABEL] * len(wall) + [CYTO_LABEL] * len(cyto),
                                 fmap):
            groups[lab].extend(t for d, t in children if d == 2)
        for lab, tags in groups.items():
            gmsh.model.addPhysicalGroup(2, sorted(set(tags)), lab)

        # Size field: fine near every curve (wall faces, tonoplast), coarse
        # in the bulk cytoplasm.
        curves = [t for _, t in gmsh.model.getEntities(1)]
        f_d = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(f_d, "CurvesList", curves)
        gmsh.model.mesh.field.setNumber(f_d, "Sampling", 200)
        f_t = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(f_t, "InField", f_d)
        gmsh.model.mesh.field.setNumber(f_t, "SizeMin", h_fine)
        gmsh.model.mesh.field.setNumber(f_t, "SizeMax", h_coarse)
        gmsh.model.mesh.field.setNumber(f_t, "DistMin", 0.15)
        gmsh.model.mesh.field.setNumber(f_t, "DistMax", 2.0)
        gmsh.model.mesh.field.setAsBackgroundMesh(f_t)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0)
        gmsh.option.setNumber("Mesh.Algorithm", 6)
        gmsh.option.setNumber("Mesh.Smoothing", 10)
        gmsh.option.setNumber("Mesh.Optimize", 1)
        try:
            gmsh.option.setNumber("Mesh.OptimizeNetgen", 1)
        except Exception:
            pass
        gmsh.model.mesh.generate(2)
        os.makedirs(os.path.dirname(path), exist_ok=True)
        gmsh.write(path)
        _, elems, _ = gmsh.model.mesh.getElements(2)
        return int(sum(len(e) for e in elems))
    finally:
        gmsh.finalize()


# ------------------------------------------------------------------- main ---
SEEDS = [11, 12, 13, 14, 15]


def main(h_fine=0.08, h_coarse=0.6, suffix=""):
    import pandas as pd
    os.makedirs(OUT_DIR, exist_ok=True)
    target = OCCUPANCY * BOX.protoplast_area
    rows = []

    m = fused_margin(target)
    vac = fused_rect(m)
    area, perim, nv = vacuole_geometry(vac)
    path = os.path.join(MESH_DIR, f"fused{suffix}.msh")
    ntri = build_mesh(path, vac, h_fine=h_fine, h_coarse=h_coarse)
    rows.append(dict(name="fused", kind="fused", seed=np.nan, n_lobes=1,
                     lobe_radius=np.nan, tube_width=np.nan, margin=m,
                     vac_area=area, tonoplast_perimeter=perim, n_pieces=nv,
                     n_triangles=ntri, mesh=os.path.relpath(path, ROOT)))
    print(f"fused     margin={m:.3f}  A={area:.2f}  P={perim:.2f}  tri={ntri}",
          flush=True)

    for seed in SEEDS:
        vac = tubulated(seed)
        r = match_width(vac, target)
        area, perim, nv = vacuole_geometry(vac, r)
        name = f"tubulated_{seed}"
        path = os.path.join(MESH_DIR, f"{name}{suffix}.msh")
        ntri = build_mesh(path, vac, r, h_fine=h_fine, h_coarse=h_coarse)
        np.savez(os.path.join(MESH_DIR, f"{name}_layout.npz"), pts=vac["pts"],
                 edges=np.array(vac["edges"]), width=r)
        rows.append(dict(name=name, kind="tubulated", seed=vac["seed"],
                         n_lobes=len(vac["pts"]), lobe_radius=r / 2,
                         tube_width=r, margin=np.nan,
                         vac_area=area, tonoplast_perimeter=perim, n_pieces=nv,
                         n_triangles=ntri, mesh=os.path.relpath(path, ROOT)))
        print(f"{name}  nodes={len(vac['pts'])}  w={r:.3f}  A={area:.2f}  "
              f"P={perim:.2f}  pieces={nv}  tri={ntri}", flush=True)

    df = pd.DataFrame(rows)
    df["protoplast_area"] = BOX.protoplast_area
    df["occupancy"] = df.vac_area / BOX.protoplast_area
    # 2D -> characteristic radius r_eff = 2 A / P (exact for discs)
    df["r_eff_um"] = 2 * df.vac_area / df.tonoplast_perimeter
    df["perimeter_ratio"] = df.tonoplast_perimeter / df.tonoplast_perimeter.iloc[0]
    for k, v in asdict(BOX).items():
        df[f"box_{k}"] = v
    out = os.path.join(OUT_DIR, f"geometry_summary{suffix}.csv")
    df.to_csv(out, index=False)
    print("wrote", out)
    return df


if __name__ == "__main__":
    if len(sys.argv) > 1 and sys.argv[1] == "fine":
        main(h_fine=0.05, h_coarse=0.4, suffix="_fine")
    else:
        main()
