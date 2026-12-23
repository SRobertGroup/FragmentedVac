"""
Growth FEM pieces for the realistic TZ cell model (bvpy GBVP).

GrowingCellForm(MorphoElasticForm)
    Elastic energy W(F_e) det(F_g) (St Venant-Kirchhoff, E by label, plane
    stress), plus
      * a hydrostatic turgor P in the fluid cytoplasm (alpha = 0: isosmotic,
        no hydrostatic difference across the tonoplast), written as a
        FOLLOWER load in the current configuration:
            -P int_cyto J F^-T : grad v dX  +  P oint_tonoplast J F^-T N . v dS
        The first term is -P int div_x v over the current cytoplasm area; the
        second removes its tonoplast share (vacuolar pressure P on the other
        side). Net effect: pressure P on the inner face of the wall.
      * the neighbouring cell of the file on the top face (a cut through the
        shared transverse wall): its protoplast pushes down with P over the
        protoplast width, its lateral walls pull up with P W_in / (2 t). The
        traction is self-equilibrated, so the transverse wall does not bulge
        and the lateral walls carry the axial load P W_in / 2 each, as in a
        file of cells.
    P is a fe.Constant (`form.turgor`) so P(t) can be assigned between steps.

CellGrowth(AbstractGrowth)
    Increment computed per triangle in numpy from the exact P1 deformation
    gradient, then F_g <- (I + G) F_g (left multiplication, i.e. in the
    intermediate configuration, where the elastic strain is defined):
      * wall (label 1): axial Lockhart growth,
            G = phi dt max(E_e,yy - eps_y, 0) e_y (x) e_y
        (transverse microfibrils: the wall extends along the root axis only)
      * cytoplasm (label 2): Maxwell fluid, G = f (U_e - I), U_e = sqrt(C_e),
        f = 1 - exp(-dt / tau). With tau ~ 1 s and dt ~ minutes, f = 1: the
        elastic strain is removed exactly every step, so the cytoplasm carries
        only the hydrostatic pressure, at any total deformation.

Used by growth_fem.py (realistic TZ cell, Supplemental Fig. S10). The toy-cell
simulations of Supplemental Fig. S8 use src/function/run_model.py.
"""

import math

import fenics as fe
import numpy as np
import ufl

from bvpy.vforms.plasticity import MorphoElasticForm, AbstractGrowth

WALL, CYTO = 1, 2


def indicator(mesh, cdata, label):
    V0 = fe.FunctionSpace(mesh, "DG", 0)
    chi = fe.Function(V0)
    vals = np.zeros(V0.dim())
    lab = cdata.array()
    dm = V0.dofmap()
    for c in range(mesh.num_cells()):
        vals[dm.cell_dofs(c)[0]] = float(lab[c] == label)
    chi.vector()[:] = vals
    return chi


class GrowingCellForm(MorphoElasticForm):
    """See module docstring. `geom` = dict(W, L, t): outer width, outer
    length and wall thickness (um); the top face is y = L."""

    def __init__(self, *args, turgor=0.0, geom=None, follower=True,
                 neighbour=True, **kwargs):
        super().__init__(*args, **kwargs)
        # bvpy vforms only accept new attributes with a leading underscore
        self._turgor = fe.Constant(float(turgor))
        self._geom = geom
        self._follower = follower
        self._neighbour = neighbour
        self._chi = None

    @property
    def turgor(self):
        """fe.Constant holding P (MPa); assign() it between steps."""
        return self._turgor

    def construct_form(self, u, v, sol):
        F = self.grad_deformation(sol, ref="lagrangian")
        F_e = self.F_e(F)
        W = self.compute_potential_energy(F_e)
        thickness = self.get_parameter("thickness")
        energy = fe.det(self.F_g) * thickness * W * self.dx
        lhs = fe.derivative(energy, sol, v)

        mesh = v.function_space().mesh()
        if self._chi is None:
            self._chi = indicator(mesh, self.dx.subdomain_data(), CYTO)
        chi = self._chi
        P = self.turgor
        N = fe.FacetNormal(mesh)
        if self._follower:
            J = fe.det(F)
            Finv_T = fe.inv(F).T
            lhs += (-P * J * fe.inner(Finv_T, fe.grad(v)) * self.dx(CYTO)
                    + P * chi * J * fe.dot(fe.dot(Finv_T, N), v) * self.ds)
        else:   # dead load, = PressurisedCytoplasmForm with alpha = 0
            lhs += (-P * fe.div(v) * self.dx(CYTO)
                    + P * chi * fe.dot(v, N) * self.ds)

        if self._neighbour:
            Wd, L, t = self._geom["W"], self._geom["L"], self._geom["t"]
            x = fe.SpatialCoordinate(mesh)
            in_wall = ufl.Or(ufl.lt(x[0], t), ufl.gt(x[0], Wd - t))
            ty = ufl.conditional(in_wall, P * (Wd - 2 * t) / (2 * t), -P)
            top = ufl.conditional(ufl.gt(x[1], L - 1e-6), 1.0, 0.0)
            # exterior facets on y = L only (chi = 0 there: wall cells)
            lhs -= top * ty * v[1] * (1 - chi) * self.ds

        self.lhs = lhs

    def set_expression(self):
        self._expression = ("psi(F_e)det(F_g)dx - P J F^-T:grad v dx(cyto) "
                            "+ P J F^-T N.v ds(tonoplast) - t_top.v ds(top)")


# ------------------------------------------------------------ kinematics ----
class P1Kinematics:
    """Per-triangle in-plane deformation gradients of a P1 displacement."""

    def __init__(self, mesh):
        self.mesh = mesh
        self.cells = mesh.cells()
        xy = mesh.coordinates()[:, :2]
        self.xy = xy
        a, b, c = (xy[self.cells[:, k]] for k in range(3))
        D = np.stack([b - a, c - a], axis=-1)          # (n, 2, 2) columns
        self.Dinv = np.linalg.inv(D)
        self.area0 = 0.5 * np.abs(np.linalg.det(D))
        self.nv = mesh.num_vertices()

    def displacement(self, sol):
        vals = sol.compute_vertex_values(self.mesh)
        n = self.nv
        return np.column_stack([vals[:n], vals[n:2 * n]])

    def F(self, sol):
        p = self.xy + self.displacement(sol)
        a, b, c = (p[self.cells[:, k]] for k in range(3))
        d = np.stack([b - a, c - a], axis=-1)
        return d @ self.Dinv


class DG0Tensor:
    """numpy (n_cells, 2, 2) <-> fe DG0 3x3 tensor function (zz = 1)."""

    def __init__(self, mesh):
        self.V = fe.TensorFunctionSpace(mesh, "DG", 0)
        n = mesh.num_cells()
        dim = mesh.geometry().dim()
        self.dim = dim
        idx = np.zeros((n, dim, dim), dtype=np.int64)
        for i in range(dim):
            for j in range(dim):
                dm = self.V.sub(i * dim + j).dofmap()
                idx[:, i, j] = [dm.cell_dofs(c)[0] for c in range(n)]
        self.idx = idx

    def to_function(self, A2):
        n = A2.shape[0]
        full = np.zeros((n, self.dim, self.dim))
        full[:, :2, :2] = A2
        if self.dim == 3:
            full[:, 2, 2] = 1.0
        f = fe.Function(self.V)
        vec = np.zeros(self.V.dim())
        vec[self.idx.ravel()] = full.ravel()
        f.vector()[:] = vec
        return f


def sqrtm_spd2(C):
    """Square root of a batch of symmetric positive-definite 2x2 matrices."""
    w, Q = np.linalg.eigh(C)
    return Q @ (np.sqrt(np.clip(w, 1e-12, None))[..., None] * np.swapaxes(Q, -1, -2))


class CellGrowth(AbstractGrowth):
    """Wall: axial Lockhart growth. Cytoplasm: Maxwell relaxation."""

    def __init__(self, mesh, labels, phi, eps_y, tau_cyto=1.0 / 3600.0):
        super().__init__()
        self.type = "cell-growth"
        self.kin = P1Kinematics(mesh)
        self.dg0 = DG0Tensor(mesh)
        self.labels = np.asarray(labels)
        self.wall = self.labels == WALL
        self.cyto = self.labels == CYTO
        self.phi = phi          # 1 / (strain * h)
        self.eps_y = eps_y
        self.tau = tau_cyto     # h (default 1 s)
        n = len(self.labels)
        self.Fg2 = np.tile(np.eye(2), (n, 1, 1))
        self.last_G = np.zeros((n, 2, 2))

    def elastic_strain(self, sol):
        F = self.kin.F(sol)
        Fe = F @ np.linalg.inv(self.Fg2)
        Ce = np.swapaxes(Fe, -1, -2) @ Fe
        return F, Fe, Ce, 0.5 * (Ce - np.eye(2))

    def get_growth_increment(self):
        dt = self.dt
        _, _, Ce, Ee = self.elastic_strain(self.prev_solution)
        G = np.zeros_like(Ce)
        drive = np.clip(Ee[:, 1, 1] - self.eps_y, 0.0, None)
        G[self.wall, 1, 1] = self.phi * dt * drive[self.wall]
        f = 1.0 - math.exp(-dt / self.tau)
        G[self.cyto] = f * (sqrtm_spd2(Ce[self.cyto]) - np.eye(2))
        self.last_G = G
        self.growth_incr = None   # applied in numpy, see apply_growth

    def apply_growth(self, u, v, sol):
        self.prev_solution = sol
        self.get_growth_increment()
        self.Fg2 = (np.eye(2) + self.last_G) @ self.Fg2
        Fg = self.dg0.to_function(self.Fg2)
        self._prev_growth = Fg
        self.plastic_vform.F_g = Fg
        return self.plastic_vform.get_form(u, v, sol)

    def set_identity(self):
        self.Fg2 = np.tile(np.eye(2), (len(self.labels), 1, 1))
        return self.dg0.to_function(self.Fg2)
