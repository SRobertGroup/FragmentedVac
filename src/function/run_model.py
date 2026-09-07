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


def solve_ramp(domain, pressure, steps=8, young_by_label=None,
               poisson=POISSON, verbose=False):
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
                                initial_guess=previous)
        previous = solution
        if verbose:
            print(f"    ramp {k}/{steps}  P={p:.5f} MPa", flush=True)
    return solution, vform


def solve(domain, pressure, young_by_label=None, poisson=POISSON,
          initial_guess=None):
    """Solve the inflation problem at a given vacuolar turgor pressure (MPa).

    Turgor is applied as a follower normal traction on the vacuolar boundaries
    only (the vacuoles are holes in the mesh, so those are the internal
    contours). Lateral walls are pinned in x, which restricts expansion to the
    longitudinal axis; top and bottom are free.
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
    fixy = (right | left) & Boundary(f'near(y, {ymed} )')
    vacuole = Boundary('all') & ~left & ~right & ~top & ~bottom

    bcs = [NormalNeumann(val=-pressure, boundary=vacuole),
           dirichlet(0, boundary=right, subspace=0),
           dirichlet(0, boundary=right, subspace=2),
           dirichlet(0, boundary=left, subspace=0),
           dirichlet(0, boundary=left, subspace=2),
           dirichlet(0, boundary=fixy, subspace=1)]

    young = HeterogeneousParameter(domain.cdata,
                                   young_by_label or YOUNG_BY_LABEL)
    potential = StVenantKirchoffPotential(young=young, poisson=poisson)
    vform = HyperElasticForm(potential_energy=potential,
                             source=[0., 0., 0.], plane_stress=True)

    problem = BVP(domain=domain, vform=vform, bc=bcs)
    if initial_guess is not None:
        # Same mesh and element, so the dof layouts match and the vector can be
        # copied straight in as the Newton starting point.
        problem.solution.vector()[:] = initial_guess.vector()[:]
    problem.solve(linear_solver='mumps',
                  krylov_solver={'absolute_tolerance': 1e-13},
                  absolute_tolerance=1e-9, relative_tolerance=1e-9)
    return problem.solution, vform
