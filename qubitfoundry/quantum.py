"""Electrons in the interface plane.

Single electron: 2D effective-mass Schrodinger equation on a uniform grid (second-order finite
differences, hard walls at the grid edge). The vertical (z) motion is assumed frozen in its lowest
subband; the vertical extent enters only through the softened Coulomb kernel.

Two electrons: exact diagonalisation (full configuration interaction) in the product basis of the
lowest M single-electron orbitals, separated into singlet (symmetric) and triplet (antisymmetric)
spatial states. Exchange J = E(lowest triplet) - E(lowest singlet).
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from .units import HBAR2_2M0, E2_4PIEPS0, M_T_SI, EPS_SI, EPS_SIO2


class Grid2D:
    def __init__(self, x, y):
        self.x, self.y = np.asarray(x, float), np.asarray(y, float)
        self.dx, self.dy = self.x[1] - self.x[0], self.y[1] - self.y[0]
        self.X, self.Y = np.meshgrid(self.x, self.y, indexing='ij')
        self.shape = self.X.shape
        self.dA = self.dx * self.dy


def kinetic(grid, mass=M_T_SI):
    """-hbar^2/(2m) Laplacian (meV), Dirichlet boundaries."""
    nx, ny = grid.shape
    t = HBAR2_2M0 / mass
    def lap1(n, h):
        return sp.diags([np.ones(n - 1), -2 * np.ones(n), np.ones(n - 1)], [-1, 0, 1]) / h**2
    L = sp.kron(lap1(nx, grid.dx), sp.identity(ny)) + sp.kron(sp.identity(nx), lap1(ny, grid.dy))
    return (-t * L).tocsr()


def single_particle(grid, U, n_states=8, mass=M_T_SI):
    """Lowest eigenstates of T + U, U in meV on the grid. Returns energies (meV) and orbitals
    normalised so that sum |psi|^2 dA = 1 (shape n_states x nx x ny)."""
    H = kinetic(grid, mass) + sp.diags(U.ravel())
    sigma = U.min() - 1.0
    E, V = spla.eigsh(H, k=n_states, sigma=sigma, which='LM', tol=1e-12)
    o = np.argsort(E); E, V = E[o], V[:, o]
    V = V / np.sqrt(grid.dA)
    psi = V.T.reshape(n_states, *grid.shape)
    for k in range(n_states):          # fix the sign convention: largest lobe positive
        if psi[k].ravel()[np.abs(psi[k]).argmax()] < 0: psi[k] *= -1
    return E, psi


def coulomb_kernel(grid, eps=None, soft=2.0):
    """Softened 2D Coulomb kernel on a doubled grid for linear (non-periodic) FFT convolution.
    eps defaults to the image-charge average at the Si/SiO2 interface, (eps_Si + eps_SiO2)/2;
    `soft` (nm) stands in for the finite vertical extent of the wavefunction."""
    eps = eps or 0.5 * (EPS_SI + EPS_SIO2)
    nx, ny = grid.shape
    kx = np.fft.fftfreq(2 * nx, 1.0 / (2 * nx)) * grid.dx
    ky = np.fft.fftfreq(2 * ny, 1.0 / (2 * ny)) * grid.dy
    RX, RY = np.meshgrid(kx, ky, indexing='ij')
    K = E2_4PIEPS0 / eps / np.sqrt(RX**2 + RY**2 + soft**2)
    return np.fft.rfft2(K)


def convolve(grid, Kf, rho):
    nx, ny = grid.shape
    pad = np.zeros((2 * nx, 2 * ny)); pad[:nx, :ny] = rho
    out = np.fft.irfft2(np.fft.rfft2(pad) * Kf, s=pad.shape)
    return out[:nx, :ny] * grid.dA


def two_electron_integrals(grid, psi, Kf):
    """(ab|cd) = int int psi_a(r) psi_b(r) V(r-r') psi_c(r') psi_d(r') for real orbitals."""
    M = len(psi)
    W = {}
    for c in range(M):
        for d in range(c, M):
            W[c, d] = W[d, c] = convolve(grid, Kf, psi[c] * psi[d])
    G = np.empty((M, M, M, M))
    for a in range(M):
        for b in range(a, M):
            pab = psi[a] * psi[b]
            for c in range(M):
                for d in range(c, M):
                    v = (pab * W[c, d]).sum() * grid.dA
                    G[a, b, c, d] = G[b, a, c, d] = G[a, b, d, c] = G[b, a, d, c] = v
    return G


def two_electron(E1, G):
    """Full CI for two electrons in M orbitals with energies E1 and integrals G (chemists' notation).
    Returns (singlet energies, triplet energies), each sorted ascending."""
    M = len(E1)
    # spatial product basis |a b> = psi_a(r1) psi_b(r2); <ab|H|cd> = (E_a+E_b) d_ac d_bd + (ac|bd)
    H = np.einsum('ac,bd->abcd', np.diag(E1), np.eye(M)) + np.einsum('ac,bd->abcd', np.eye(M), np.diag(E1))
    H = H + G.transpose(0, 2, 1, 3)
    H = H.reshape(M * M, M * M)
    P = np.zeros((M * M, M * M))            # particle-exchange operator
    for a in range(M):
        for b in range(M):
            P[a * M + b, b * M + a] = 1.0
    S = 0.5 * (np.eye(M * M) + P); A = 0.5 * (np.eye(M * M) - P)
    def project(Q):
        w, U = np.linalg.eigh(Q); U = U[:, w > 0.5]
        return np.linalg.eigvalsh(U.T @ H @ U)
    return project(S), project(A)


def exchange(grid, U, n_orb=8, soft=2.0, eps=None, mass=M_T_SI):
    """Singlet-triplet splitting J (meV) for two electrons in potential U (meV)."""
    E1, psi = single_particle(grid, U, n_orb, mass)
    G = two_electron_integrals(grid, psi, coulomb_kernel(grid, eps, soft))
    s, t = two_electron(E1, G)
    return t[0] - s[0], dict(E1=E1, singlet=s, triplet=t, psi=psi, G=G)


def charging_energy(grid, psi0, soft=2.0, eps=None):
    """On-site Coulomb energy U = (00|00) of one orbital (meV): the cost of adding a second electron."""
    Kf = coulomb_kernel(grid, eps, soft)
    return float((psi0**2 * convolve(grid, Kf, psi0**2)).sum() * grid.dA)
