"""Checks against results that are known exactly or computed independently."""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

from qubitfoundry.units import HBAR2_2M0, M_T_SI, E2_4PIEPS0
from qubitfoundry.electrostatics import Gate, gate_potential, poisson_layered, rect_potential
from qubitfoundry.quantum import Grid2D, single_particle, exchange

T = HBAR2_2M0 / M_T_SI          # hbar^2/(2m*) in meV nm^2


def harmonic(grid, hw):
    r2 = grid.X**2 + grid.Y**2
    return hw**2 * r2 / (4 * T)


def test_harmonic_levels():
    """2D harmonic oscillator: E = hw (n + 1), with degeneracies 1, 2, 3, ..."""
    hw = 4.0
    x = np.linspace(-60, 60, 241)
    g = Grid2D(x, x)
    E, _ = single_particle(g, harmonic(g, hw), n_states=10)
    exact = hw * np.array([1, 2, 2, 3, 3, 3, 4, 4, 4, 4])
    assert np.max(np.abs(E - exact)) < 0.01 * hw, (E, exact)


def test_gate_far_and_near():
    """Deep under the middle of a huge gate the potential equals the gate voltage; far away it is zero."""
    big = Gate('G', -5000, 5000, -5000, 5000, V=100.0)
    assert abs(rect_potential(0.0, 0.0, 10.0, big) - 100.0) < 0.5      # edge correction ~ d/L
    small = Gate('g', -10, 10, -10, 10, V=100.0)
    assert abs(rect_potential(5000.0, 0.0, 10.0, small)) < 1e-3


def test_analytic_vs_finite_difference():
    """Closed-form gate potential (uniform dielectric) against a 3D finite-difference Laplace solve."""
    gates = [Gate('P', -15, 15, -15, 15, V=100.0)]
    x = np.arange(-120, 121, 2.0)
    phi_fd, _, _ = poisson_layered(gates, x, x, z_top=120, t_ox=10, eps_ox=3.9, eps_si=3.9, dz=1.0)
    X, Y = np.meshgrid(x, x, indexing='ij')
    phi_an = gate_potential(X, Y, 10.0, gates)
    c = len(x) // 2
    # compare near the dot, where the finite box matters least
    err = np.abs(phi_fd[c-15:c+16, c-15:c+16] - phi_an[c-15:c+16, c-15:c+16]).max()
    assert err < 3.0, err          # mV, for a 100 mV gate


def radial_energy(ell, hw, k, soft, n=4000, rmax=120.0):
    """Lowest eigenvalue of the 2D relative motion of two particles in a harmonic trap with
    interaction k/sqrt(r^2+soft^2), angular momentum ell (independent check of the CI).
    Finite-volume form of -(t/r) d/dr (r dR/dr) + t ell^2/r^2 R + V R = E R, which is regular at r = 0."""
    t_rel = 2 * T                 # reduced mass m/2
    h = rmax / n
    r = (np.arange(n) + 0.5) * h
    rf = np.arange(1, n) * h      # faces between cells
    V = hw**2 * r**2 / (4 * t_rel) + k / np.sqrt(r**2 + soft**2) + t_rel * ell**2 / r**2
    main = np.zeros(n); main[:-1] += rf; main[1:] += rf; main[-1] += rmax   # R = 0 at rmax
    A = sp.diags([-t_rel / h**2 * rf, t_rel / h**2 * main + r * V, -t_rel / h**2 * rf], [-1, 0, 1]).tocsc()
    W = sp.diags(r).tocsc()
    return spla.eigsh(A, k=1, M=W, sigma=0.0, which='LM')[0][0]


def test_two_electron_ci_against_exact_relative_motion():
    """Two electrons in a harmonic trap: CI singlet/triplet against the separated COM + relative solution."""
    hw, soft, eps = 8.0, 2.0, 60.0          # weak interaction so a modest CI basis converges
    k = E2_4PIEPS0 / eps
    x = np.linspace(-50, 50, 161)
    g = Grid2D(x, x)
    J, info = exchange(g, harmonic(g, hw), n_orb=15, soft=soft, eps=eps)
    Es = hw + radial_energy(0, hw, k, soft)
    Et = hw + radial_energy(1, hw, k, soft)
    assert abs(info['singlet'][0] - Es) < 0.02, (info['singlet'][0], Es)
    assert abs(info['triplet'][0] - Et) < 0.02, (info['triplet'][0], Et)
    assert abs(J - (Et - Es)) < 0.02, (J, Et - Es)


def test_parallel_plate_capacitance():
    """Plates spanning a box with zero-flux sides: C = eps0 eps A / d exactly."""
    from qubitfoundry.capacitance import Box3D, capacitance_matrix, EPS0_AF_PER_NM
    h = 2.0
    b = Box3D(0, 38, 0, 38, 0, 40, h)
    eps = np.full(b.shape, 3.9)
    lo = b.Z < 0.5 * h + 1e-9; hi = b.Z > 40 - 0.5 * h - 1e-9
    names, C = capacitance_matrix(b, eps, {'a': lo, 'b': hi})
    A = (b.shape[0] * h) * (b.shape[1] * h)
    d = 40.0                      # centre-to-centre distance between the two plate cell layers
    exact = EPS0_AF_PER_NM * 3.9 * A / d
    assert abs(C[0, 0] - exact) / exact < 1e-6, (C[0, 0], exact)
    assert abs(C[0, 1] + exact) / exact < 1e-6


def test_concentric_sphere_capacitance_converges():
    """Sphere inside a grounded shell, C = 4 pi eps0 / (1/a - 1/b). A sphere made of cubes is slightly too
    small, so C comes out low; the error must shrink as the grid is refined (13% at h = a/3, 9% at h = a/6)."""
    from qubitfoundry.capacitance import Box3D, capacitance_matrix, EPS0_AF_PER_NM
    a, bb = 6.0, 14.0
    exact = 4 * np.pi * EPS0_AF_PER_NM / (1 / a - 1 / bb)
    errs = []
    for h in (2.0, 1.0):
        box = Box3D(-16, 16, -16, 16, -16, 16, h)
        r = np.sqrt(box.X**2 + box.Y**2 + box.Z**2)
        names, C = capacitance_matrix(box, np.ones(box.shape), {'s': r <= a, 'shell': r >= bb})
        errs.append(abs(C[0, 0] - exact) / exact)
    assert errs[1] < errs[0] and errs[1] < 0.10, errs


def test_tunnel_coupling_against_exact_double_well():
    """Anticrossing tunnel coupling of a double square well (hard walls, finite barrier) against the exact
    transcendental solution. The sharp barrier gives first-order grid error, so two grids are extrapolated."""
    from qubitfoundry.doubledot import square_double_well_splitting, tunnel_coupling
    L, b, V0, hw = 40.0, 8.0, 5.0, 6.0
    exact = square_double_well_splitting(L, b, V0)
    vals = []
    for dx in (0.5, 0.25):
        x = np.arange(-L + dx, L - dx + 1e-9, dx)
        y = np.arange(-25, 25 + 1e-9, 0.5)
        g = Grid2D(x, y)
        U = np.where(np.abs(g.X) < b / 2, V0, 0.0) + hw**2 * g.Y**2 / (4 * T)
        t, eps0 = tunnel_coupling(g, U, (-(L + b / 2) / 2, (L + b / 2) / 2), eps_window=0.5)
        assert abs(eps0) < 1e-4            # symmetric wells anticross at zero detuning
        vals.append(2 * t)
    assert abs(vals[1] - exact) / exact < 0.03, (vals, exact)
    extrapolated = 2 * vals[1] - vals[0]
    assert abs(extrapolated - exact) / exact < 0.005, (extrapolated, exact)


def _gaussian_dot(hw=4.0, dx=0.5, half=40.0):
    """Ground state of a 2D harmonic dot on a grid whose points sit at half-integer multiples of dx, so that
    steps placed on integer multiples of dx fall exactly between grid points."""
    x = np.arange(-half + dx / 2, half, dx)
    g = Grid2D(x, x)
    E, psi = single_particle(g, harmonic(g, hw), n_states=1)
    l = np.sqrt(2 * T / hw)              # |psi|^2 ~ exp(-r^2 / l^2), l^2 = hbar / (m omega)
    return g, psi[0], l


def test_valley_single_step_against_exact():
    """A straight monolayer step at x = s under a harmonic dot: R = P + (1 - P) exp(-i theta), with
    P = (1 + erf(s / l)) / 2 the probability on the lower terrace. A step through the centre gives |cos(theta/2)|."""
    from math import erf
    from qubitfoundry.valley import step_factor, THETA
    g, psi, l = _gaussian_dot()
    assert abs(step_factor(g, psi, np.zeros(g.shape, int)) - 1) < 1e-9
    for s in (0.0, 3.0, 7.5, -12.0):
        n = (lambda s_: (lambda X, Y: (X >= s_).astype(int)))(s)
        P = 0.5 * (1 + erf(s / l))
        exact = P + (1 - P) * np.exp(-1j * THETA)
        R = step_factor(g, psi, n)
        assert abs(R - exact) < 3e-3, (s, R, exact)
    assert abs(abs(step_factor(g, psi, lambda X, Y: (X >= 0).astype(int))) - abs(np.cos(THETA / 2))) < 3e-3


def test_valley_staircase_against_exact():
    """Regular staircase (miscut substrate) under a harmonic dot: R = sum_n P_n exp(-i theta n) with P_n the
    exact Gaussian weight of terrace n. Steps fall anywhere inside grid cells; sub-cell sampling places them."""
    from math import erf
    from qubitfoundry.valley import step_factor, staircase, THETA, STEP
    g, psi, l = _gaussian_dot(dx=0.5, half=36.0)
    for miscut, offset in ((0.5, 0.0), (1.0, 2.0), (2.0, -1.0), (0.2, 5.3)):
        L = STEP / np.tan(np.radians(miscut))
        R = step_factor(g, psi, staircase(miscut, 0.0, offset), oversample=16)
        cdf = lambda u: 0.5 * (1 + erf(u / l))
        exact = sum((cdf(offset + (k + 1) * L) - cdf(offset + k * L)) * np.exp(-1j * THETA * k) for k in range(-60, 61))
        assert abs(R - exact) < 3e-3, (miscut, R, exact)


def test_yield_estimator_against_exact():
    """Monte Carlo yield over random staircase positions (and random directions, irrelevant for a round dot)
    against the exact yield from the closed-form terrace sum, within 3 binomial standard errors."""
    from qubitfoundry.yielddesign import StepEnsemble, dot_yield, exact_gaussian_yield, gaussian_staircase_R
    g, psi, l = _gaussian_dot(dx=0.5, half=36.0)
    assert abs(gaussian_staircase_R(l, 0.5, [0.0])[0] - 0.2228) < 1e-3     # same value as the staircase test
    for miscut, r_min in ((0.2, 0.5), (0.3, 0.3)):
        ens = StepEnsemble(600, seed=3, miscut_deg=miscut)
        p, se = dot_yield(ens.reduction(g, psi, oversample=8), r_min=r_min)
        exact = exact_gaussian_yield(l, miscut, r_min)
        assert abs(p - exact) < 3 * max(se, 0.01), (miscut, p, se, exact)


def test_layout_defaults_reproduce_princeton():
    """The generalised layout with default arguments is the Princeton layout: gate centres every 60 nm and the same
    potential as the explicit gate list."""
    from qubitfoundry.layouts import princeton, potential, nominal, centres
    from qubitfoundry.electrostatics import Gate
    assert centres() == dict(TL=-60.0, PL=0.0, TM=60.0, PR=120.0, TR=180.0)
    g = Grid2D(np.arange(-60, 181, 4.0), np.arange(-40, 41, 4.0))
    V = nominal()
    al = [Gate(n, c - 25, c + 25, -40, 40, V[n]) for n, c in (('TL', -60), ('PL', 0), ('TM', 60), ('PR', 120), ('TR', 180))]
    poly = [Gate('a', -2000, 2000, 40, 2000, 0.0), Gate('b', -2000, 2000, -2000, -40, 0.0)]
    ref = -(gate_potential(g.X, g.Y, 52.0, al) + gate_potential(g.X, g.Y, 30.0, poly))
    assert np.max(np.abs(potential(g, V) - ref)) < 1e-12
