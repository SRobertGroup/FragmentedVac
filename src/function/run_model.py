"""
Reusable driver for the single-cell vacuole FEM.

Wraps the boundary conditions, material assignment and solve that were
previously written out longhand in each notebook cell, so that new geometries
and parameter sweeps reuse exactly the same mechanical setup as the pre-print
runs.

Adrien Heymans / revision response, 2026
"""

import os
import numpy as np
import fenics as fe

from bvpy import BVP
from bvpy.domains import CustomDomainGmsh
from bvpy.utils.pre_processing import HeterogeneousParameter
from bvpy.vforms import HyperElasticForm
from bvpy.vforms.elasticity import StVenantKirchoffPotential
from bvpy.boundary_conditions import NormalNeumann, dirichlet, Boundary
from subprocess import call, DEVNULL

from vforms import PressurisedCytoplasmForm, IncompressibleCytoplasmForm

# Material labels: 1 = cell wall, 2 = cytoplasm/symplast, 3 = cell interface.
# NOTE these are the values actually used for the published runs. The submitted
# Methods text states 1 MPa / 0.01 MPa, which is a 100x transcription error; the
# ratio (100:1) is correct either way.
YOUNG_BY_LABEL = {1: 100, 2: 1, 3: 1}
POISSON = 0.3
DEFAULT_CLSCALE = 0.05


def build_mesh(geo_path, clscale=DEFAULT_CLSCALE, force=False):
    """Mesh a .geo with GMSH and load it as a bvpy domain."""
    msh_path = os.path.splitext(geo_path)[0] + ".msh"
    if force or not os.path.exists(msh_path):
        call(["gmsh", geo_path, "-2", "-clscale", f"{clscale}"],
             stdout=DEVNULL, stderr=DEVNULL)
    if not os.path.exists(msh_path):
        raise RuntimeError(f"GMSH produced no mesh for {geo_path}")
    return CustomDomainGmsh(fname=msh_path)


def mid_height_nodes(coords, tol=1e-6):
    """Boundary selecting one vertex per lateral wall, the one nearest mid-height.

    Used with method='pointwise' to remove the rigid translation in y while
    leaving both lateral walls free to lengthen.

    Round-2 fix. The published runs used
        (right | left) & Boundary('near(y, ymed)'),
    which bvpy compiles without the parentheses as
        near(x, xmin) || near(x, xmax) && near(y, ymed).
    Because && binds tighter than ||, the whole left wall was clamped in y,
    and the right-wall term (a single point, applied topologically) matched
    no facet.
    """
    xmin, xmax = coords[:, 0].min(), coords[:, 0].max()
    ymid = 0.5 * (coords[:, 1].min() + coords[:, 1].max())
    terms = []
    for x0 in (xmin, xmax):
        on_wall = np.isclose(coords[:, 0], x0, atol=tol)
        y0 = coords[on_wall, 1][np.argmin(np.abs(coords[on_wall, 1] - ymid))]
        terms.append(f'(near(x[0], {x0!r}, {tol}) && near(x[1], {y0!r}, {tol}))')
    # bvpy's parser cannot combine near() calls inside one expression (that is
    # why its operators wrap them as symbols), so the C++ condition is compiled
    # directly and placed in a Boundary instance.
    boundary = Boundary('near(x, 0)')
    boundary._string = ' || '.join(terms)
    boundary._domain = fe.CompiledSubDomain(boundary._string)
    return boundary


def count_inverted(solution):
    """Number of triangles whose in-plane area changes sign (folded elements).

    St Venant-Kirchhoff admits spurious folded equilibria under compression,
    which a cold Newton solve at full load can land on. Callers retry by
    pressure continuation when this is non-zero.
    """
    mesh = solution.function_space().mesh()
    xy = mesh.coordinates()[:, :2]
    n = mesh.num_vertices()
    vals = solution.compute_vertex_values(mesh)
    xy_def = xy + np.column_stack([vals[:n], vals[n:2 * n]])
    cells = mesh.cells()

    def area(p):
        a, b, c = p[cells[:, 0]], p[cells[:, 1]], p[cells[:, 2]]
        return ((b[:, 0] - a[:, 0]) * (c[:, 1] - a[:, 1])
                - (c[:, 0] - a[:, 0]) * (b[:, 1] - a[:, 1]))
    return int((area(xy_def) * area(xy) <= 0).sum())


def solve_ramp(domain, pressure, steps=8, young_by_label=None,
               poisson=POISSON, verbose=False, alpha=1.0,
               formulation="volume", degree=1, incompressible=None):
    """Solve by pressure continuation, for geometries Newton cannot reach cold.

    Thin tubules make the single-shot solve diverge, so the load is applied
    incrementally with each step seeded from the previous converged state.
    Returns the same thing as `solve` at the full pressure; the continuation
    path does not affect the answer, only whether Newton finds it (elasticity
    here is path-independent, and this is checked against `solve` on the
    geometries where both work).
    """
    previous = None
    solution = vform = None
    for k in range(1, steps + 1):
        p = pressure * k / steps
        solution, vform = solve(domain, p, young_by_label, poisson,
                                initial_guess=previous, alpha=alpha,
                                formulation=formulation, degree=degree,
                                incompressible=incompressible)
        previous = solution
        if verbose:
            print(f"    ramp {k}/{steps}  P={p:.5f} MPa", flush=True)
    return solution, vform


def solve(domain, pressure, young_by_label=None, poisson=POISSON,
          initial_guess=None, alpha=1.0, formulation="volume", degree=1,
          incompressible=None):
    """Solve the inflation problem at a given vacuolar turgor pressure (MPa).

    Vacuolar turgor is applied as a normal traction on the vacuolar boundaries
    (the vacuoles are holes in the mesh, so those are the internal contours).
    bvpy's NormalNeumann uses a fixed reference-configuration normal field, so
    this is a dead load and not a follower load. Lateral walls are pinned in
    x, which restricts expansion to the longitudinal axis; top and bottom are
    free.

    `alpha` partitions turgor between the tonoplast and the cytoplasm (round-2
    revision). The tonoplast carries a hydrostatic difference alpha * P, and
    the cytoplasm carries a hydrostatic pressure (1 - alpha) * P, which loads
    the wall through the wall/cytoplasm interface. alpha = 1 is the published
    model and uses exactly the published form. alpha = 0 is a fully
    pressurised, isosmotic protoplast with no hydrostatic difference across
    the tonoplast.

    `degree` is the Lagrange order of the displacement (1 = published).
    `incompressible`, if given, is dict(mu=..., kappa=...) in MPa: the
    cytoplasm then uses IncompressibleCytoplasmForm (in-plane area-conserving
    neo-Hookean), and its Young's modulus in `young_by_label` should be
    negligible. Use with degree=2.
    """
    mesh = domain.mesh
    coords = mesh.coordinates()
    xmin, xmax = coords[:, 0].min(), coords[:, 0].max()
    ymin, ymax = coords[:, 1].min(), coords[:, 1].max()
    ymed = np.median(coords[:, 1])

    left = Boundary(f'near(x, {xmin})')
    right = Boundary(f'near(x, {xmax})')
    bottom = Boundary(f'near(y, {ymin})')
    top = Boundary(f'near(y, {ymax})')
    fixy = mid_height_nodes(coords)
    vacuole = Boundary('all') & ~left & ~right & ~top & ~bottom

    # Net hydrostatic difference across the tonoplast; the remaining
    # (1 - alpha) * P is carried by the cytoplasm (PressurisedCytoplasmForm).
    bcs = [NormalNeumann(val=-alpha * pressure, boundary=vacuole),
           dirichlet(0, boundary=right, subspace=0),
           dirichlet(0, boundary=right, subspace=2),
           dirichlet(0, boundary=left, subspace=0),
           dirichlet(0, boundary=left, subspace=2),
           dirichlet(0, boundary=fixy, subspace=1, method='pointwise')]

    young = HeterogeneousParameter(domain.cdata,
                                   young_by_label or YOUNG_BY_LABEL)
    potential = StVenantKirchoffPotential(young=young, poisson=poisson)
    if incompressible is not None:
        vform = IncompressibleCytoplasmForm(potential_energy=potential,
                                            source=[0., 0., 0.],
                                            plane_stress=True,
                                            cyto_pressure=(1.0 - alpha) * pressure,
                                            formulation=formulation,
                                            mu_c=incompressible["mu"],
                                            kappa_c=incompressible["kappa"])
    elif alpha == 1.0:
        vform = HyperElasticForm(potential_energy=potential,
                                 source=[0., 0., 0.], plane_stress=True)
    else:
        vform = PressurisedCytoplasmForm(potential_energy=potential,
                                         source=[0., 0., 0.],
                                         plane_stress=True,
                                         cyto_pressure=(1.0 - alpha) * pressure,
                                         formulation=formulation)

    if degree != 1:
        vform.set_element_order(degree)
    problem = BVP(domain=domain, vform=vform, bc=bcs)
    if initial_guess is not None:
        # Same mesh and element, so the dof layouts match and the vector can be
        # copied straight in as the Newton starting point.
        problem.solution.vector()[:] = initial_guess.vector()[:]
    problem.solve(linear_solver='mumps',
                  krylov_solver={'absolute_tolerance': 1e-13},
                  absolute_tolerance=1e-9, relative_tolerance=1e-9)
    return problem.solution, vform
