"""
Programmatic mesh generation for arbitrary vacuole configurations.

The committed .geo files hard-code the vacuole as a fixed set of circles whose
curve-loop IDs are referenced by hand, which cannot express a boolean-unioned
connected network. This builds the same cell geometry through the GMSH Python
API instead, so lobes, necks and arrangements can be varied while the outer
geometry, subdomain labels and mesh resolution stay identical to the published
meshes.

Cell geometry (unchanged from single_cell_{f,h}vac.geo):
  inner protoplast : rounded rectangle (0,0)-(6,6), corner radius 1.0
  outer wall edge  : rounded rectangle (-0.2,-0.2)-(6.2,6.2), corner radius 1.2
  interface        : the four corner pieces squaring that off to [-0.2,6.2]^2
  vacuoles         : holes cut out of the protoplast

Physical surface labels: 1 = cell wall, 2 = cytoplasm, 3 = interface.

Adrien Heymans / revision response, 2026
"""

import math
import gmsh

WALL_LABEL, CYTO_LABEL, INTER_LABEL = 1, 2, 3

INNER = (0.0, 0.0, 6.0, 6.0, 1.0)          # x, y, dx, dy, corner radius
OUTER = (-0.2, -0.2, 6.4, 6.4, 1.2)
SQUARE = (-0.2, -0.2, 6.4, 6.4)

TARGET_VACUOLE_AREA = math.pi * 2.8 ** 2   # 24.6301 um^2, the published value

# The nine lobe centres and radii from single_cell_fvac.geo.
FRAGMENTED_LOBES = [
    (5.19, 3.50, 0.75), (3.11, 5.14, 0.82), (1.13, 2.65, 0.99),
    (2.79, 1.02, 0.99), (5.16, 5.12, 0.76), (1.20, 4.75, 1.09),
    (0.96, 0.83, 0.79), (3.30, 3.28, 0.99), (4.85, 1.60, 1.13),
]
FUSED_LOBES = [(3.0, 3.0, 2.8)]

# Tubule connectivity between those lobes (indices into FRAGMENTED_LOBES).
#
# TREE_EDGES is acyclic and is what the study uses. RETICULATE_EDGES adds the
# cycles a real vacuolar network has, but in a 2D section any cycle encloses a
# pocket of cytoplasm and cuts it off from the rest: the material domain then
# falls into several disconnected pieces, and the enclosed ones carry pressure
# on their boundary with no Dirichlet constraint, so they are unconstrained
# floating bodies and the system is singular at every pressure. (Measured: the
# reticulate mesh has 4 connected components and fails to converge even at
# 5e-4 MPa, at every resolution from 0.10 down to 0.03.) This is a genuine
# limitation of working in a plane, not a meshing problem -- in 3D a reticulate
# network leaves the cytoplasm connected.
TREE_EDGES = [(7, 0), (7, 2), (7, 1), (7, 3), (7, 8),
              (1, 5), (1, 4), (3, 6)]
RETICULATE_EDGES = TREE_EDGES + [(5, 2), (0, 4), (0, 8)]
NETWORK_EDGES = TREE_EDGES          # default: keeps the cytoplasm connected


def grid_lobes(n_side, clearance=0.05):
    """A regular n_side x n_side grid of equal lobes holding the target area.

    Splitting a fixed vacuolar area into N = n_side^2 equal discs multiplies the
    tonoplast perimeter by exactly sqrt(N), so this series is a clean dose
    response of growth against membrane length with the arrangement style held
    constant. Radii stay inside the optimal square packing for every n_side used
    here (1, 2, 3, 4, 5).
    """
    n = n_side ** 2
    r = 2.8 / math.sqrt(n)
    _, _, dx, dy, corner = INNER

    # Inset so the outermost lobes clear both the straight edges and the rounded
    # corners, leaving a minimum layer of cytoplasm. Without the clearance the
    # N = 4 lobes come out exactly tangent to the protoplast boundary, which
    # leaves no cytoplasm at all at the contact points -- unphysical, and it
    # distorts the comparison.
    m = r + clearance
    if m < corner:
        # centre sits in a corner quadrant: keep it clear of the arc as well
        m = max(m, corner - (corner - r - clearance) / math.sqrt(2))
    if n_side == 1:
        return [(dx / 2, dy / 2, r)]
    step = (dx - 2 * m) / (n_side - 1)
    return [(m + i * step, m + j * step, r)
            for i in range(n_side) for j in range(n_side)]


def grid_tree_edges(n_side):
    """A spanning tree over an n_side x n_side grid of lobes (comb pattern).

    Acyclic on purpose: any cycle would enclose cytoplasm and disconnect it, see
    the note on TREE_EDGES.
    """
    def idx(i, j):
        return i * n_side + j
    edges = [(idx(i, 0), idx(i + 1, 0)) for i in range(n_side - 1)]
    for i in range(n_side):
        edges += [(idx(i, j), idx(i, j + 1)) for j in range(n_side - 1)]
    return edges


def perturbed_lobes(lobes, rng, sigma=0.15, margin=0.02, max_tries=20000):
    """Jitter lobe centres without letting them overlap or leave the protoplast.

    Free random packing is not an option at the occupancy used here: nine discs
    of r = 0.933 in a 6x6 square are close to the optimal packing (r = 1.0), so
    random sequential placement essentially never succeeds. At ~70% vacuolar
    occupancy the arrangement is nearly forced, which is itself worth reporting.
    This measures sensitivity to arrangement within the feasible set instead.
    """
    _, _, dx, dy, corner = INNER
    for _ in range(max_tries):
        out = []
        for x, y, r in lobes:
            out.append((min(max(x + rng.gauss(0, sigma), r + margin),
                            dx - r - margin),
                        min(max(y + rng.gauss(0, sigma), r + margin),
                            dy - r - margin), r))
        ok = all(math.hypot(out[i][0] - out[j][0], out[i][1] - out[j][1])
                 > out[i][2] + out[j][2] + margin
                 for i in range(len(out)) for j in range(i + 1, len(out)))
        if ok:
            return out
    raise RuntimeError("no valid perturbation found")


def random_lobes(n, rng, margin=0.05, max_tries=200000):
    """n equal area-matched lobes at random non-overlapping positions.

    Used to measure how much the hand-picked arrangement in the published .geo
    matters, by repeating the same N with different packings.
    """
    r = 2.8 / math.sqrt(n)
    _, _, dx, dy, corner = INNER
    placed = []
    tries = 0
    while len(placed) < n and tries < max_tries:
        tries += 1
        x = rng.uniform(r + margin, dx - r - margin)
        y = rng.uniform(r + margin, dy - r - margin)
        # keep clear of the rounded corners of the protoplast
        for cx, cy in ((corner, corner), (dx - corner, corner),
                       (corner, dy - corner), (dx - corner, dy - corner)):
            if (x - cx) * (dx / 2 - cx) < 0 and (y - cy) * (dy / 2 - cy) < 0:
                if math.hypot(x - cx, y - cy) > corner - r - margin:
                    break
        else:
            if all(math.hypot(x - px, y - py) > 2 * r + margin
                   for px, py, _ in placed):
                placed.append((x, y, r))
    if len(placed) < n:
        raise RuntimeError(f"could not place {n} lobes of radius {r:.3f}")
    return placed


def _neck(occ, p0, p1, width):
    """A rectangular tubule of given width joining two lobe centres."""
    x0, y0 = p0
    x1, y1 = p1
    length = math.hypot(x1 - x0, y1 - y0)
    angle = math.atan2(y1 - y0, x1 - x0)
    tag = occ.addRectangle(0.0, -width / 2.0, 0.0, length, width)
    occ.rotate([(2, tag)], 0, 0, 0, 0, 0, 1, angle)
    occ.translate([(2, tag)], x0, y0, 0)
    return tag


def build(geo_out, lobes, edges=None, neck_width=0.0, mesh_size=0.05,
          scale=1.0, verbose=False, curvature_nodes=0, do_mesh=True):
    """Mesh one cell configuration and write it to `geo_out` (.msh).

    lobes       : list of (xc, yc, r)
    edges       : list of (i, j) lobe pairs to join with tubules, or None
    neck_width  : tubule width in um (ignored when edges is None)
    scale       : multiplies every lobe radius, used to area-match
    """
    # bvpy's CustomDomainGmsh drives gmsh too and finalizes it on garbage
    # collection, so never assume the session state we inherit.
    try:
        if gmsh.isInitialized():
            gmsh.finalize()
    except Exception:
        pass
    gmsh.initialize()
    try:
        return _build(geo_out, lobes, edges, neck_width, mesh_size, scale,
                      verbose, curvature_nodes, do_mesh)
    finally:
        try:
            if gmsh.isInitialized():
                gmsh.finalize()
        except Exception:
            pass


def _build(geo_out, lobes, edges, neck_width, mesh_size, scale, verbose,
           curvature_nodes=0, do_mesh=True):
    gmsh.option.setNumber("General.Terminal", 1 if verbose else 0)
    gmsh.model.add("cell")
    occ = gmsh.model.occ

    inner = occ.addRectangle(INNER[0], INNER[1], 0, INNER[2], INNER[3],
                             roundedRadius=INNER[4])
    outer = occ.addRectangle(OUTER[0], OUTER[1], 0, OUTER[2], OUTER[3],
                             roundedRadius=OUTER[4])
    square = occ.addRectangle(SQUARE[0], SQUARE[1], 0, SQUARE[2], SQUARE[3])

    vac_tags = [occ.addDisk(xc, yc, 0, r * scale, r * scale)
                for xc, yc, r in lobes]
    if edges and neck_width > 0:
        for i, j in edges:
            vac_tags.append(_neck(occ, lobes[i][:2], lobes[j][:2], neck_width))

    occ.synchronize()

    vac = [(2, vac_tags[0])]
    if len(vac_tags) > 1:
        vac, _ = occ.fuse([(2, vac_tags[0])], [(2, t) for t in vac_tags[1:]])

    wall, _ = occ.cut(occ.copy([(2, outer)]), occ.copy([(2, inner)]))
    inter, _ = occ.cut(occ.copy([(2, square)]), occ.copy([(2, outer)]))
    cyto, _ = occ.cut(occ.copy([(2, inner)]), occ.copy(vac))

    occ.remove([(2, inner), (2, outer), (2, square)] + vac, recursive=True)
    occ.synchronize()

    # Fragment the three regions against each other so the mesh is conformal
    # across subdomain interfaces, tracking which children came from which.
    pieces = wall + inter + cyto
    frag, fmap = occ.fragment(pieces, [])
    occ.synchronize()

    groups = {WALL_LABEL: [], INTER_LABEL: [], CYTO_LABEL: []}
    labels = ([WALL_LABEL] * len(wall) + [INTER_LABEL] * len(inter)
              + [CYTO_LABEL] * len(cyto))
    for label, children in zip(labels, fmap):
        groups[label].extend(t for d, t in children if d == 2)

    for label, tags in groups.items():
        if tags:
            gmsh.model.addPhysicalGroup(2, sorted(set(tags)), label)

    vac_area = sum(gmsh.model.occ.getMass(2, t)
                   for t in groups[CYTO_LABEL])
    vac_area = _protoplast_area() - vac_area

    if not do_mesh:
        # The vacuolar area comes from the CAD geometry, not the mesh, so the
        # area-matching search can skip meshing entirely.
        return vac_area

    gmsh.option.setNumber("Mesh.MeshSizeMax", mesh_size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", mesh_size / 5.0)
    # Boolean unions leave sliver elements at the tubule/lobe junctions, which
    # stall Newton at any pressure (it fails even at 5e-4 MPa). Frontal-Delaunay
    # plus the smoothing/optimisation passes clear them; curvature refinement
    # resolves the small tubule radii.
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", curvature_nodes)
    gmsh.option.setNumber("Mesh.Smoothing", 10)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    try:
        gmsh.option.setNumber("Mesh.OptimizeNetgen", 1)
    except Exception:
        pass
    gmsh.model.mesh.generate(2)
    gmsh.write(geo_out)
    return vac_area


def contracted_lobes(lobes, factor):
    """Pull the lobe centres toward their centroid by `factor`.

    Below about factor 0.8 neighbouring lobes start to overlap and fuse into a
    single connected vacuole, which is a way of making an interconnected lumen
    without thin tubules. Tubules joined to much fatter lobes leave reentrant
    corners in the union, and the elastic stress there is singular, so Newton
    fails and refining the mesh makes it worse rather than better.
    """
    cx = sum(x for x, _, _ in lobes) / len(lobes)
    cy = sum(y for _, y, _ in lobes) / len(lobes)
    return [(cx + factor * (x - cx), cy + factor * (y - cy), r)
            for x, y, r in lobes]


def probe(lobes, edges=None, neck_width=0.0, scale=1.0):
    """Geometry only: vacuolar area, component count and perimeter, no mesh."""
    try:
        if gmsh.isInitialized():
            gmsh.finalize()
    except Exception:
        pass
    gmsh.initialize()
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("probe")
        occ = gmsh.model.occ
        tags = [occ.addDisk(x, y, 0, r * scale, r * scale) for x, y, r in lobes]
        if edges and neck_width > 0:
            for i, j in edges:
                tags.append(_neck(occ, lobes[i][:2], lobes[j][:2], neck_width))
        occ.synchronize()
        vac = [(2, tags[0])]
        if len(tags) > 1:
            vac, _ = occ.fuse([(2, tags[0])], [(2, t) for t in tags[1:]])
        occ.synchronize()
        area = sum(occ.getMass(2, t) for _, t in vac)
        perim = sum(occ.getMass(1, t)
                    for d, t in gmsh.model.getBoundary(vac, oriented=False)
                    if d == 1)
        return dict(area=area, n_vacuoles=len(vac), perimeter=perim)
    finally:
        try:
            if gmsh.isInitialized():
                gmsh.finalize()
        except Exception:
            pass


def _protoplast_area():
    """Area of the rounded inner rectangle: 6x6 minus the four corner bites."""
    _, _, dx, dy, r = INNER
    return dx * dy - (4 - math.pi) * r ** 2


def find_scale(lobes, edges=None, neck_width=0.0,
               target=TARGET_VACUOLE_AREA, tol=1e-5, max_iter=60):
    """Bisect the lobe scale factor so the vacuolar area matches `target`.

    Tubules add area, so a connected network needs slightly smaller lobes to
    hold total vacuolar area fixed -- which is what makes the comparison against
    the fused and fragmented cases meaningful. No mesh is generated here, so
    the search is cheap and its result is independent of mesh resolution.
    """
    lo, hi, mid, area = 0.3, 1.3, 1.0, None
    for _ in range(max_iter):
        mid = 0.5 * (lo + hi)
        area = build(None, lobes, edges, neck_width, scale=mid, do_mesh=False)
        if abs(area - target) < tol:
            break
        if area > target:
            hi = mid
        else:
            lo = mid
    return mid, area


def build_area_matched(geo_out, lobes, edges=None, neck_width=0.0,
                       mesh_size=0.05, target=TARGET_VACUOLE_AREA,
                       tol=1e-5, max_iter=60, verbose=False,
                       curvature_nodes=0, scale=None):
    """Area-match then mesh. Pass `scale` to reuse a previously found factor."""
    if scale is None:
        scale, _ = find_scale(lobes, edges, neck_width, target, tol, max_iter)
    area = build(geo_out, lobes, edges, neck_width, mesh_size, scale=scale,
                 verbose=verbose, curvature_nodes=curvature_nodes)
    return area, scale
