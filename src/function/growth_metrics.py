"""
Direct computation of deformed cell area from the FEM solution.

Replaces the ParaView -> ImageJ -> R alpha-shape chain used in analysis.R.
The outer boundary of the mesh is the exact square [-0.2, 6.2]^2 (the "inter"
corner surfaces square off the rounded outer rectangle). Its four sides can
therefore be walked in order, giving the deformed outline as an explicit closed
polygon whose area follows from the shoelace formula -- exact for the P1
displacement field, and with no point-cloud export or alpha-shape
reconstruction.

Note the meshes are 2D manifolds embedded in 3D (tdim 2, gdim 3), which is why
bvpy carries a third displacement component; only the in-plane components move
the outline.

Adrien Heymans / revision response, 2026
"""

import fenics as fe
import numpy as np

# Reference outer square: 6.4 x 6.4 um
XMIN, XMAX = -0.2, 6.2
YMIN, YMAX = -0.2, 6.2
INITIAL_AREA = (XMAX - XMIN) * (YMAX - YMIN)  # 40.96 um^2

_TOL = 1e-8


def _outer_boundary_measure(mesh):
    """Tag the four straight outer sides and return the matching ds measure."""
    markers = fe.MeshFunction("size_t", mesh, mesh.topology().dim() - 1, 0)

    class Outer(fe.SubDomain):
        def inside(self, x, on_boundary):
            if not on_boundary:
                return False
            return (
                fe.near(x[0], XMIN, _TOL)
                or fe.near(x[0], XMAX, _TOL)
                or fe.near(x[1], YMIN, _TOL)
                or fe.near(x[1], YMAX, _TOL)
            )

    Outer().mark(markers, 1)
    return fe.Measure("ds", domain=mesh, subdomain_data=markers)(1)


def outline_polygon(solution):
    """Deformed outer outline as an ordered counter-clockwise polygon (N, 2).

    The four sides are walked bottom -> right -> top -> left, each sorted along
    its own axis, so the traversal is counter-clockwise by construction. Corner
    vertices are shared between two sides and are de-duplicated.
    """
    mesh = solution.function_space().mesh()
    coords = mesh.coordinates()
    nv = mesh.num_vertices()

    vals = solution.compute_vertex_values(mesh)     # component-major
    ux, uy = vals[0:nv], vals[nv:2 * nv]
    x, y = coords[:, 0], coords[:, 1]

    sides = [
        (np.abs(y - YMIN) < _TOL, x),    # bottom, left -> right
        (np.abs(x - XMAX) < _TOL, y),    # right,  bottom -> top
        (np.abs(y - YMAX) < _TOL, -x),   # top,    right -> left
        (np.abs(x - XMIN) < _TOL, -y),   # left,   top -> bottom
    ]
    order = np.concatenate(
        [np.where(mask)[0][np.argsort(key[np.where(mask)[0]], kind="stable")]
         for mask, key in sides]
    )

    keep = np.ones(len(order), dtype=bool)
    keep[1:] = order[1:] != order[:-1]
    order = order[keep]
    if len(order) > 1 and order[0] == order[-1]:
        order = order[:-1]

    return np.column_stack([x[order] + ux[order], y[order] + uy[order]])


def deformed_area(solution):
    """Enclosed area of the deformed outer outline, in um^2 (shoelace)."""
    p = outline_polygon(solution)
    px, py = p[:, 0], p[:, 1]
    return 0.5 * abs(np.dot(px, np.roll(py, -1)) - np.dot(py, np.roll(px, -1)))


def relative_growth(solution, initial_area=INITIAL_AREA):
    """Relative area increase of the deformed cell outline (fraction, not %).

    Lateral x-displacement is pinned on both side walls, so the width is fixed
    and this is equivalent to longitudinal engineering strain.
    """
    return (deformed_area(solution) - initial_area) / initial_area


def vacuole_perimeter(mesh):
    """Total reference tonoplast length, i.e. the boundary that is not outer.

    For the published meshes this returns 17.59 um (fused) and 52.21 um
    (fragmented); their ratio is the 2.968 factor quoted in the manuscript.
    """
    markers = fe.MeshFunction("size_t", mesh, mesh.topology().dim() - 1, 0)

    class Inner(fe.SubDomain):
        def inside(self, x, on_boundary):
            if not on_boundary:
                return False
            return not (
                fe.near(x[0], XMIN, _TOL)
                or fe.near(x[0], XMAX, _TOL)
                or fe.near(x[1], YMIN, _TOL)
                or fe.near(x[1], YMAX, _TOL)
            )

    Inner().mark(markers, 1)
    ds_inner = fe.Measure("ds", domain=mesh, subdomain_data=markers)(1)
    return fe.assemble(fe.Constant(1.0) * ds_inner)


def n_components(mesh):
    """Number of connected components of the meshed material domain.

    Must be 1. Anything more means part of the cytoplasm has been cut off (a
    cycle in a tubule network encloses it), leaving a floating body that carries
    pressure but no Dirichlet constraint, so the solve is singular at every
    pressure. Cheaper to check here than to diagnose as a Newton failure.
    """
    import numpy as np
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components

    tri = mesh.cells()
    n = mesh.num_vertices()
    rows = np.concatenate([tri[:, 0], tri[:, 1], tri[:, 2]])
    cols = np.concatenate([tri[:, 1], tri[:, 2], tri[:, 0]])
    adj = coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    return connected_components(adj, directed=False)[0]


def vacuole_area(mesh, protoplast_area=None):
    """Total vacuolar (hole) area in um^2, by subtraction from the outer square.

    The meshed domain is wall + cytoplasm + corner interfaces; the vacuoles are
    holes, so their area is the outer square minus the meshed material area.
    """
    meshed = fe.assemble(fe.Constant(1.0) * fe.dx(domain=mesh))
    total = INITIAL_AREA if protoplast_area is None else protoplast_area
    return total - meshed
