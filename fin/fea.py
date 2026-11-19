"""3D linear-elastic FEA of one fin (scikit-fem).

Mesh: the fin planform is a trapezoid, so a rectangular grid of hexahedra
mapped bilinearly onto it fits the geometry exactly. Elements are 27-node
quadratic hexahedra (ElementHex2), which handle plate bending well with only
one or two elements through the 4 mm thickness.

Boundary conditions: root face clamped (all displacements zero), which is the
idealisation of a through-the-wall fin glued into the motor tube and filleted
at the airframe. A real root is a little softer, so tip deflections here are a
lower bound and root stresses are representative.

Loads: 'tip' puts a uniform traction on the tip face; 'pressure' a uniform
pressure on one face (aerodynamic load spread over the panel).

Stress near the clamped edge rises without limit as the mesh is refined (a
known feature of an idealised clamp), so the stress used for design is read
one fin thickness out from the root, on the surface, and checked for mesh
convergence.
"""
import numpy as np
from skfem import (MeshHex, ElementHex2, ElementVector, Basis, FacetBasis,
                   asm, condense, solve, LinearForm)
from skfem.models.elasticity import linear_elasticity, lame_parameters, linear_stress


def build_mesh(fin, nx, ny, nz):
    m = MeshHex.init_tensor(np.linspace(0, 1, nx + 1), np.linspace(0, 1, ny + 1),
                            np.linspace(-fin.thickness / 2, fin.thickness / 2, nz + 1))
    xi, eta, z = m.p
    x = xi * ((1 - eta) * fin.root_chord + eta * fin.tip_chord) + eta * fin.sweep
    y = eta * fin.span
    return MeshHex(np.vstack([x, y, z]), m.t)


def solve_fin(fin, mat, load, nx=40, ny=30, nz=2):
    """Solve one load case. load = ('tip', F) or ('pressure', N_total).
    Returns a dict with the mesh, displacement and stress probes."""
    mesh = build_mesh(fin, nx, ny, nz)
    e = ElementVector(ElementHex2())
    basis = Basis(mesh, e, intorder=4)
    lam, mu = lame_parameters(mat.E, mat.nu)
    K = asm(linear_elasticity(lam, mu), basis)

    kind, F = load
    tol = 1e-9
    if kind == 'tip':
        facets = mesh.facets_satisfying(lambda x: np.abs(x[1] - fin.span) < tol)
        traction = F / (fin.tip_chord * fin.thickness)
    else:
        facets = mesh.facets_satisfying(lambda x: np.abs(x[2] - fin.thickness / 2) < tol)
        traction = F / fin.area
    fb = FacetBasis(mesh, e, facets=facets, intorder=4)

    @LinearForm
    def push(v, w):
        return traction * v[2]          # load in +z, normal to the fin

    f = asm(push, fb)
    root = mesh.facets_satisfying(lambda x: np.abs(x[1]) < tol)
    D = basis.get_dofs(root).all()
    u = solve(*condense(K, f, D=D))

    # stresses at the quadrature points
    C = linear_stress(lam, mu)
    g = basis.interpolate(u).grad               # (3, 3, nelem, nqp)
    s = C(0.5 * (g + g.transpose(1, 0, 2, 3)))  # stress from the symmetric strain
    vm = np.sqrt(0.5 * ((s[0, 0] - s[1, 1])**2 + (s[1, 1] - s[2, 2])**2 + (s[2, 2] - s[0, 0])**2)
                 + 3 * (s[0, 1]**2 + s[1, 2]**2 + s[0, 2]**2))

    # project the spanwise bending stress and von Mises onto a continuous field for probing
    sbasis = basis.with_element(ElementHex2())
    syy = sbasis.project(s[1, 1])
    vmp = sbasis.project(vm)

    uz = u[basis.nodal_dofs[2]]
    tip_nodes = np.abs(mesh.p[1] - fin.span) < tol
    return {'mesh': mesh, 'basis': basis, 'sbasis': sbasis, 'u': u,
            'syy': syy, 'vm': vmp, 'vm_qp_max': float(vm.max()),
            'tip_deflection': float(np.abs(uz[tip_nodes]).max()),
            'ndof': basis.N}


def root_line(fin, offset, n=200):
    """Points along the chord on the +z surface, at distance `offset` out from the root.
    With the load in +z this surface is in compression; the -z surface carries the
    same stress in tension, so magnitudes are used."""
    eta = offset / fin.span
    c = (1 - eta) * fin.root_chord + eta * fin.tip_chord
    xi = np.linspace(0.002, 0.998, n)
    x = eta * fin.sweep + xi * c
    return np.vstack([x, np.full(n, offset), np.full(n, fin.thickness / 2 * 0.999)]), xi


def stress_at(res, pts, mat, d=1e-6):
    """Stress tensor at arbitrary points, from central differences of the
    displacement field inside the element (exact for the element's own polynomial,
    no smoothing). Returns |sigma_yy| (spanwise bending stress) and von Mises."""
    b = res['basis']
    lam, mu = lame_parameters(mat.E, mat.nu)
    G = np.zeros((3, 3, pts.shape[1]))
    for j in range(3):
        dp = np.zeros((3, 1)); dp[j] = d
        up = b.probes(pts + dp) @ res['u']
        um = b.probes(pts - dp) @ res['u']
        G[:, j] = (up - um).reshape(3, -1) / (2 * d)   # probes are ordered [ux.., uy.., uz..]
    eps = 0.5 * (G + G.transpose(1, 0, 2))
    tr = eps[0, 0] + eps[1, 1] + eps[2, 2]
    sig = 2 * mu * eps + lam * tr * np.eye(3)[:, :, None]
    vm = np.sqrt(0.5 * ((sig[0, 0] - sig[1, 1])**2 + (sig[1, 1] - sig[2, 2])**2
                        + (sig[2, 2] - sig[0, 0])**2)
                 + 3 * (sig[0, 1]**2 + sig[1, 2]**2 + sig[0, 2]**2))
    return np.abs(sig[1, 1]), vm
