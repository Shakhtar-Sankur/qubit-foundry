"""Capacitance matrix of gates, electron reservoirs and a quantum dot in a layered dielectric.

The dot is treated as a conductor (the electron puddle), which is the standard constant-interaction
picture used to read charging energies and lever arms from Coulomb diamonds:

    E_C = e^2 / C_sigma        alpha_gate = C_gate,dot / C_sigma

Maxwell capacitance matrix from field energies: with phi_i the potential when conductor i is at 1 V
and every other conductor at 0 V,

    C_ij = integral eps0 eps(r) grad(phi_i) . grad(phi_j) dV

Outer boundaries are zero-flux (no ground at the box edge), so all charge ends on the conductors.
Uniform grid spacing h (nm) in x, y and z; eps is given per cell.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

EPS0_AF_PER_NM = 8.8541878128e-3     # eps_0 in aF/nm
E_CHARGE = 1.602176634e-19           # C
E2_OVER_AF_MEV = E_CHARGE / 1e-18 * 1e3  # e^2/C in meV when C is in aF: e/(1 aF) = 160.2 mV


class Box3D:
    """Cell-centred grid: nx x ny x nz cells of size h, origin at (x0, y0, z0) = centre of cell 0."""

    def __init__(self, x0, x1, y0, y1, z0, z1, h):
        self.h = h
        self.x = np.arange(x0, x1 + 1e-9, h)
        self.y = np.arange(y0, y1 + 1e-9, h)
        self.z = np.arange(z0, z1 + 1e-9, h)
        self.shape = (len(self.x), len(self.y), len(self.z))
        self.X, self.Y, self.Z = np.meshgrid(self.x, self.y, self.z, indexing='ij')


def _laplacian(box, eps):
    """Finite-volume -div(eps grad) with zero-flux outer faces; face eps = harmonic mean."""
    nx, ny, nz = box.shape
    N = nx * ny * nz
    idx = np.arange(N).reshape(box.shape)
    rows, cols, vals = [], [], []
    diag = np.zeros(N)
    for axis in range(3):
        a = [slice(None)] * 3; b = [slice(None)] * 3
        a[axis] = slice(0, -1); b[axis] = slice(1, None)
        ea, eb = eps[tuple(a)], eps[tuple(b)]
        ef = 2 * ea * eb / (ea + eb)                 # face permittivity
        ia, ib = idx[tuple(a)].ravel(), idx[tuple(b)].ravel()
        w = ef.ravel()
        rows += [ia, ib]; cols += [ib, ia]; vals += [-w, -w]
        np.add.at(diag, ia, w); np.add.at(diag, ib, w)
    rows.append(np.arange(N)); cols.append(np.arange(N)); vals.append(diag)
    # h^2 / h cancel to a factor h for a cell volume h^3: div(eps grad) * h^3 = sum(eps_f (phi_b - phi_a)) * h
    return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))


def capacitance_matrix(box, eps, conductors, tol=1e-9):
    """conductors: dict name -> boolean mask (box.shape). Returns (names, C in aF)."""
    names = list(conductors)
    L = _laplacian(box, eps)
    fixed = np.zeros(box.shape, bool)
    for m in conductors.values():
        fixed |= m
    f = fixed.ravel(); free = ~f
    Lff = L[free][:, free].tocsc()
    Lfc = L[free][:, f]
    solve = spla.factorized(Lff) if Lff.shape[0] < 600_000 else None
    phis = []
    for n in names:
        vfix = conductors[n].ravel()[f].astype(float)   # 1 V on this conductor, 0 on the others
        rhs = -Lfc @ vfix
        if solve is not None:
            x = solve(rhs)
        else:
            x, info = spla.cg(Lff, rhs, rtol=tol, maxiter=50000)
        phi = np.zeros(f.size); phi[free] = x; phi[f] = vfix
        phis.append(phi)
    P = np.array(phis)                                   # n_cond x N
    # C_ij = phi_i^T L phi_j * h * eps0  (field-energy form)
    C = (P @ (L @ P.T)) * box.h * EPS0_AF_PER_NM
    return names, 0.5 * (C + C.T)


def dot_figures(names, C, dot='dot'):
    """Charging energy (meV), total capacitance (aF) and lever arm of every gate on the dot."""
    i = names.index(dot)
    csig = C[i, i]
    lever = {n: -C[i, j] / csig for j, n in enumerate(names) if n != dot}
    return dict(E_C=E2_OVER_AF_MEV / csig, C_sigma=csig, lever=lever)
