"""Double quantum dots: tunnel coupling from the anticrossing, as it is measured.

A detuning potential tilts one dot against the other. The two lowest single-electron levels anticross;
the smallest gap between them, over detuning, is 2t (t = tunnel coupling). This is the same quantity a
charge sensor or microwave resonator measures in experiments.
"""
import numpy as np
from scipy.optimize import minimize_scalar
from .quantum import single_particle
from .units import M_T_SI


def detuning_potential(grid, centres):
    """Unit detuning: +1/2 meV at the left dot centre, -1/2 meV at the right, linear in x between and beyond."""
    xl, xr = centres
    return (grid.X - 0.5 * (xl + xr)) / (xl - xr)


def gap(grid, U, eps, D, mass=M_T_SI):
    E, _ = single_particle(grid, U + eps * D, n_states=2, mass=mass)
    return E[1] - E[0]


def tunnel_coupling(grid, U, centres, eps_window=5.0, mass=M_T_SI, tol=1e-6):
    """Return (t, eps0): t in meV from the minimum anticrossing gap, eps0 the detuning (meV) where it occurs."""
    D = detuning_potential(grid, centres)
    res = minimize_scalar(lambda e: gap(grid, U, e, D, mass), bounds=(-eps_window, eps_window),
                          method='bounded', options={'xatol': tol})
    if abs(res.x) > 0.98 * eps_window:
        raise ValueError('no anticrossing inside the detuning window: the dots may have merged into one')
    return 0.5 * res.fun, res.x


def square_double_well_splitting(L, b, V0, mass=M_T_SI):
    """Exact splitting E_odd - E_even (meV) of a 1D double square well: hard walls at +-L, barrier V0 for |x| < b/2.

    Matching cos/sin solutions in the wells to cosh/sinh in the barrier gives
        even:  -k cot(k (L - b/2)) = kappa tanh(kappa b / 2)
        odd:   -k cot(k (L - b/2)) = kappa coth(kappa b / 2)
    with E = (hbar^2 / 2m) k^2 and kappa^2 = (2m/hbar^2)(V0 - E).
    """
    from scipy.optimize import brentq
    from .units import HBAR2_2M0
    t = HBAR2_2M0 / mass
    w = L - b / 2
    def f(E, odd):
        k = np.sqrt(E / t); kap = np.sqrt((V0 - E) / t)
        rhs = kap / np.tanh(kap * b / 2) if odd else kap * np.tanh(kap * b / 2)
        return -k / np.tan(k * w) - rhs
    # the lowest even and odd states lie below the single-well ground level pi^2 t / w^2 (when V0 is large)
    e1 = np.pi**2 * t / w**2
    grid = np.linspace(1e-9 * e1, min(V0, 4 * e1) * (1 - 1e-9), 20001)
    roots = {}
    for odd in (False, True):
        vals = [f(E, odd) for E in grid]
        for a, c, fa, fc in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):
            if np.isfinite(fa) and np.isfinite(fc) and fa * fc < 0 and abs(fa - fc) < 1e6:
                roots[odd] = brentq(f, a, c, args=(odd,), xtol=1e-14); break
    return roots[True] - roots[False]
