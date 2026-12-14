"""
Hyperelastic vform with a hydrostatic pressure carried by the cytoplasm.

Round-2 revision (Reviewer 1): in the published model turgor acts only on the
tonoplast, and the cytoplasm is an unpressurised elastic solid. Here the
cytoplasm (subdomain `cyto_label`) also carries a pressure p_c. Its Cauchy
stress is then sigma_elastic - p_c I, so the pressure is in addition to the
elastic response, not a replacement for it.

The extra virtual work of a uniform cytoplasmic pressure is

    -p_c * int_{cyto} div(v) dx  =  -p_c * oint_{d cyto} v.n ds,

where d cyto is the tonoplast plus the wall/cytoplasm interface. On the
tonoplast, vacuolar and cytoplasmic pressure act on opposite faces of the
membrane, so only their difference is a load there. That difference is
applied separately, as bvpy's NormalNeumann with value alpha * P (see
run_model.solve). This form therefore contributes only the interface part:

    tonoplast            : P_v - p_c  (= alpha * P,       NormalNeumann)
    wall/cyto interface  : p_c        (= (1 - alpha) * P, this form)

With alpha = 0 the tonoplast carries no hydrostatic difference (the reviewer's
isosmotic case). Turgor then reaches the wall through the whole protoplast,
and the vacuole is only a soft inclusion in the cytoplasm.

Two formulations are implemented, and they must agree:

  'volume'    : -p_c div(v) dx(cyto), with its tonoplast share removed
                exactly using the facet normal. Only the interface load
                remains, and no interior-facet orientation is needed.
  'interface' : the interface traction written directly as an interior-facet
                (dS) integral. Used only as a cross-check.

Both are dead loads in the reference configuration, as bvpy's NormalNeumann
is (it uses a fixed vertex normal field). alpha = 1 reproduces the published
solutions exactly.

Adrien Heymans / round-2 revision, 2026
"""

import fenics as fe
import numpy as np

from bvpy.vforms import HyperElasticForm


def _indicator(mesh, cdata, label):
    """DG0 function equal to 1 on cells with `label`, 0 elsewhere."""
    V0 = fe.FunctionSpace(mesh, "DG", 0)
    chi = fe.Function(V0)
    dofmap = V0.dofmap()
    vals = np.zeros(V0.dim())
    is_label = cdata.array() == label
    for c in range(mesh.num_cells()):
        vals[dofmap.cell_dofs(c)[0]] = float(is_label[c])
    chi.vector()[:] = vals
    return chi


def _interface_facets(mesh, cdata, cyto_label):
    """Mark interior facets shared by a cytoplasm cell and a non-cytoplasm cell."""
    tdim = mesh.topology().dim()
    mesh.init(tdim - 1, tdim)
    marker = fe.MeshFunction("size_t", mesh, tdim - 1, 0)
    labels = cdata.array()
    for f in fe.facets(mesh):
        cells = f.entities(tdim)
        if len(cells) == 2:
            a, b = labels[cells[0]], labels[cells[1]]
            if (a == cyto_label) != (b == cyto_label):
                marker[f] = 1
    return marker


class PressurisedCytoplasmForm(HyperElasticForm):
    """HyperElasticForm plus a uniform hydrostatic pressure in the cytoplasm.

    Parameters
    ----------
    cyto_pressure : float
        p_c in MPa. Positive means compressive, i.e. pushing the wall outward.
    cyto_label : int
        Cell label of the cytoplasm in the mesh (2 in this repository).
    formulation : {'volume', 'interface'}
        See the module docstring. 'volume' is the default.
    All other arguments are passed to HyperElasticForm.
    """

    def __init__(self, *args, cyto_pressure=0.0, cyto_label=2,
                 formulation="volume", **kwargs):
        super().__init__(*args, **kwargs)
        if formulation not in ("volume", "interface"):
            raise ValueError(f"unknown formulation {formulation!r}")
        self._cyto_label = cyto_label
        self._formulation = formulation
        self.set_parameters(cyto_pressure=float(cyto_pressure))

    def construct_form(self, u, v, sol):
        super().construct_form(u, v, sol)

        p_c = self.get_parameter("cyto_pressure")
        mesh = v.function_space().mesh()
        cdata = self.dx.subdomain_data()
        n = fe.FacetNormal(mesh)
        # The cytoplasm indicator. On an exterior facet it takes the value of
        # the single adjacent cell, so chi * ds is exactly the tonoplast: the
        # cytoplasm reaches the mesh exterior only at the vacuolar holes.
        chi = _indicator(mesh, cdata, self._cyto_label)

        if self._formulation == "volume":
            # -p_c div v over the cytoplasm, minus its tonoplast share
            # (n is outward from the cytoplasm, i.e. into the vacuole).
            # bvpy's own ds is used because UFL allows a single
            # subdomain_data per measure type and the Neumann terms use it.
            self.lhs += (-p_c * fe.div(v) * self.dx(self._cyto_label)
                         + p_c * chi * fe.dot(v, n) * self.ds)
        else:
            dS_i = fe.Measure("dS", domain=mesh,
                              subdomain_data=_interface_facets(
                                  mesh, cdata, self._cyto_label))
            # Outward normal of the cytoplasm, on whichever side it lies.
            n_cyto = chi("+") * n("+") + chi("-") * n("-")
            self.lhs += -p_c * fe.dot(v("+"), n_cyto) * dS_i(1)

    def set_expression(self):
        self._expression = "psi(u)dx - Budx - Tudx - p_c div(v) dx(cyto)"


class IncompressibleCytoplasmForm(PressurisedCytoplasmForm):
    """Pressurised cytoplasm whose elastic part is (nearly) incompressible in-plane.

    The cytosol is essentially water (bulk modulus ~2 GPa), so it does not
    change volume on the time scale of an elastic inflation. In the plane-stress
    model, setting Poisson's ratio to 0.5 does NOT enforce this: the
    out-of-plane thickness absorbs any area change. Here the cytoplasm's own
    elastic energy is replaced by a 2D compressible neo-Hookean energy on the
    in-plane deformation F2 (the 2x2 in-plane block of F), J2 = det F2:

        W_c = mu/2 (tr(F2^T F2)/J2 - 2) + kappa/2 (J2 - 1)^2

    The first term is isochoric (shear only). The second penalises area change,
    and kappa >> mu enforces area conservation of the cytoplasm in the section.
    The vacuoles are holes, so the cell can still expand: water uptake goes to
    the vacuole. Use with P2 displacements (set_element_order(2)). The volumetric
    term is integrated with a one-point rule, which with P2 is the stable
    P2/P0 pressure pairing and avoids volumetric locking.

    The cytoplasm label must be given a negligible Young's modulus in the
    StVenantKirchoff potential, so that W_c is its only elastic energy.
    """

    def __init__(self, *args, mu_c=0.0, kappa_c=0.0, **kwargs):
        super().__init__(*args, **kwargs)
        self.set_parameters(mu_c=float(mu_c), kappa_c=float(kappa_c))

    def construct_form(self, u, v, sol):
        super().construct_form(u, v, sol)
        mu = self.get_parameter("mu_c")
        kappa = self.get_parameter("kappa_c")
        thickness = self.get_parameter("thickness")
        F = fe.Identity(3) + fe.grad(sol)
        F2 = fe.as_matrix([[F[0, 0], F[0, 1]], [F[1, 0], F[1, 1]]])
        J2 = fe.det(F2)
        dev = mu / 2 * (fe.tr(F2.T * F2) / J2 - 2)
        vol = kappa / 2 * (J2 - 1) ** 2
        lab = self._cyto_label
        energy = thickness * (
            dev * self.dx(lab)
            + vol * self.dx(lab, metadata={"quadrature_degree": 1}))
        self.lhs += fe.derivative(energy, sol, v)

    def set_expression(self):
        self._expression = ("psi(u)dx + W_c(F2)dx(cyto) - Budx - Tudx "
                            "- p_c div(v) dx(cyto)")
