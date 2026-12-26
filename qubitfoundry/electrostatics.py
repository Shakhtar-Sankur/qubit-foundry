"""Gate electrostatics.

`gate_potential` uses the closed-form result for a rectangular gate held at voltage V on the
surface of a uniform half-space, with the exposed surface between gates at 0 V ("frozen surface"):

    J. H. Davies, I. A. Larkin and E. V. Sukhorukov, J. Appl. Phys. 77, 4504 (1995).

`poisson_layered` solves Laplace's equation on a 3D grid with a dielectric stack (oxide over
silicon), so the analytic result can be checked and the oxide/silicon contrast included.
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla


class Gate:
    """Rectangular gate in the surface plane: x in [x0, x1], y in [y0, y1] (nm), voltage V (mV)."""

    def __init__(self, name, x0, x1, y0, y1, V=0.0):
        self.name, self.x0, self.x1, self.y0, self.y1, self.V = name, x0, x1, y0, y1, float(V)

    def __repr__(self):
        return f"Gate({self.name!r}, x=[{self.x0},{self.x1}], y=[{self.y0},{self.y1}], V={self.V} mV)"


def _g(u, v, d):
    return np.arctan2(u * v, d * np.sqrt(u * u + v * v + d * d))


def rect_potential(x, y, d, gate, V=None):
    """Potential (mV) at depth d below the surface due to one rectangular gate (Davies et al. 1995)."""
    V = gate.V if V is None else V
    L, R, B, T = gate.x0, gate.x1, gate.y0, gate.y1
    s = (_g(x - L, y - B, d) + _g(x - L, T - y, d) + _g(R - x, y - B, d) + _g(R - x, T - y, d))
    return V / (2 * np.pi) * s


def gate_potential(X, Y, depth, gates, voltages=None):
    """Total potential (mV) at depth `depth` from all gates. `voltages` overrides gate voltages by name."""
    voltages = voltages or {}
    phi = np.zeros_like(X, dtype=float)
    for g in gates:
        phi += rect_potential(X, Y, depth, g, voltages.get(g.name, g.V))
    return phi


def poisson_layered(gates, x, y, z_top, t_ox, eps_ox, eps_si, nz_ox=None, dz=None, voltages=None):
    """Finite-difference Laplace solve, returning the potential (mV) on the Si/SiO2 interface plane.

    Geometry: gates on the plane z = 0, oxide for 0 < z < t_ox, silicon for t_ox < z < z_top.
    Boundary conditions: on z = 0 the potential equals the gate voltage under a gate and 0 V on the
    exposed surface (the same "frozen surface" assumption as the analytic model); phi = 0 at the
    lateral edges and at z = z_top. Uniform grid spacing in x and y; spacing dz in z.
    The dielectric step is handled by harmonic averaging of eps on the faces between cells.
    """
    voltages = voltages or {}
    dx, dy = x[1] - x[0], y[1] - y[0]
    dz = dz or dx
    nz = int(round(z_top / dz)) + 1
    z = np.arange(nz) * dz
    nx, ny = len(x), len(y)
    eps = np.where(z < t_ox - 1e-9, eps_ox, eps_si)          # eps of the cell centred at each z node
    # boundary values at z = 0
    X, Y = np.meshgrid(x, y, indexing='ij')
    top = np.zeros((nx, ny))
    for g in gates:
        m = (X >= g.x0) & (X <= g.x1) & (Y >= g.y0) & (Y <= g.y1)
        top[m] = voltages.get(g.name, g.V)
    # unknowns: interior nodes 1..nx-2, 1..ny-2, 1..nz-2
    ix, iy, iz = nx - 2, ny - 2, nz - 2
    N = ix * iy * iz
    idx = lambda i, j, k: ((i - 1) * iy + (j - 1)) * iz + (k - 1)
    rows, cols, vals = [], [], []
    rhs = np.zeros(N)
    # face permittivities along z: harmonic mean between neighbours
    ez = 2 * eps[:-1] * eps[1:] / (eps[:-1] + eps[1:])
    I, J, K = np.meshgrid(np.arange(1, nx - 1), np.arange(1, ny - 1), np.arange(1, nz - 1), indexing='ij')
    I, J, K = I.ravel(), J.ravel(), K.ravel()
    p = idx(I, J, K)
    e_c = eps[K]
    cxm = e_c / dx**2; cym = e_c / dy**2
    czm = ez[K - 1] / dz**2; czp = ez[K] / dz**2
    diag = 2 * cxm + 2 * cym + czm + czp
    rows.append(p); cols.append(p); vals.append(diag)
    for di, dj, c in ((-1, 0, cxm), (1, 0, cxm), (0, -1, cym), (0, 1, cym)):
        ii, jj = I + di, J + dj
        inner = (ii >= 1) & (ii <= nx - 2) & (jj >= 1) & (jj <= ny - 2)
        rows.append(p[inner]); cols.append(idx(ii[inner], jj[inner], K[inner])); vals.append(-c[inner])
        # outer lateral boundary is phi = 0: no rhs contribution
    for dk, c in ((-1, czm), (1, czp)):
        kk = K + dk
        inner = (kk >= 1) & (kk <= nz - 2)
        rows.append(p[inner]); cols.append(idx(I[inner], J[inner], kk[inner])); vals.append(-c[inner])
        if dk == -1:
            b = kk == 0
            np.add.at(rhs, p[b], c[b] * top[I[b], J[b]])
    A = sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(N, N))
    sol = spla.spsolve(A.tocsc(), rhs) if N < 400_000 else spla.cg(A, rhs, rtol=1e-10, maxiter=20000)[0]
    phi = np.zeros((nx, ny, nz))
    phi[:, :, 0] = top
    phi[1:-1, 1:-1, 1:-1] = sol.reshape(ix, iy, iz)
    k_if = int(round(t_ox / dz))
    return phi[:, :, k_if], phi, z
