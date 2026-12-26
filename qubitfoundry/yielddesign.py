"""Qubit Yield Designer: how many fabricated dots keep enough valley splitting, and how to design for more.

A real wafer has atomic steps at the Si/SiO2 interface in places no one controls. For one gate design, the valley
splitting of a dot therefore varies from device to device. The yield of a design is the fraction of devices whose
dot keeps E_VS = E_VS,flat(F) * |R| above a target, where R is the step reduction factor (qubitfoundry.valley).

Because E_VS,flat is (to good approximation) proportional to the vertical field F, the target can be stated without
knowing the flat-interface coefficient:

    keep fraction  |R| >= r_min          (the dot keeps at least r_min of the flat-interface splitting), or
    effective field  F * |R| >= F_min     (MV/m; E_VS >= slope * F_min for any slope).

Estimates use common random numbers: every design is scored on the same set of step layouts, so differences
between designs are not sampling noise. Phase 1 covers single dots; robust double-dot design follows.
"""
import numpy as np

from .valley import step_factor, staircase, random_terraces


class StepEnsemble:
    """A fixed, reproducible set of interface step layouts.

    miscut_deg: a number (every sample has that miscut) or a (low, high) range drawn uniformly.
    Each sample has a random step direction (uniform in angle unless direction_deg is given) and a random position.
    random_terrace_nm: if set, steps are placed at random positions with this mean terrace width instead of a
    regular staircase (meander in nm adds wiggling edges)."""

    def __init__(self, n, seed=0, miscut_deg=0.2, direction_deg=None, random_terrace_nm=None, meander=0.0):
        rng = np.random.default_rng(seed)
        self.layouts = []
        for _ in range(n):
            d = rng.uniform(0, 360) if direction_deg is None else direction_deg
            if random_terrace_nm:
                self.layouts.append(random_terraces(400.0, random_terrace_nm, rng, d, meander=meander))
            else:
                m = miscut_deg if np.isscalar(miscut_deg) else rng.uniform(*miscut_deg)
                self.layouts.append(staircase(m, d, rng.uniform(-1000, 1000)))

    def reduction(self, grid, psi, oversample=4):
        """|R| for every layout, for one dot wavefunction."""
        return np.array([abs(step_factor(grid, psi, h, oversample=oversample)) for h in self.layouts])


def crop_dot(grid, psi, pad=30.0, tol=1e-10):
    """Sub-grid and wavefunction restricted to the box where |psi|^2 exceeds tol of its maximum, plus pad (nm).
    The step factor only needs the dot's own density, so this saves work on large device grids."""
    from .quantum import Grid2D
    rho = np.abs(psi) ** 2
    ix, iy = np.where(rho > tol * rho.max())
    nx, ny = int(round(pad / grid.dx)), int(round(pad / grid.dy))
    x0, x1 = max(ix.min() - nx, 0), min(ix.max() + nx + 1, grid.shape[0])
    y0, y1 = max(iy.min() - ny, 0), min(iy.max() + ny + 1, grid.shape[1])
    return Grid2D(grid.x[x0:x1], grid.y[y0:y1]), psi[x0:x1, y0:y1]


def dot_yield(R, r_min=None, F=None, F_min=None):
    """Fraction of devices meeting the target, with its binomial standard error."""
    ok = (R >= r_min) if F_min is None else (F * R >= F_min)
    p = float(np.mean(ok))
    return p, float(np.sqrt(max(p * (1 - p), 1e-12) / len(R)))


def gaussian_staircase_R(l, miscut_deg, offsets, theta=None, n_terms=200):
    """Exact |R| of a circular Gaussian dot (|psi|^2 ~ exp(-r^2 / l^2)) over a regular staircase, for an array of
    staircase offsets (nm). Direction does not matter for a circular dot."""
    from scipy.special import erf
    from .valley import THETA, STEP
    theta = THETA if theta is None else theta
    L = STEP / np.tan(np.radians(miscut_deg))
    k = np.arange(-n_terms, n_terms + 1)
    o = np.atleast_1d(np.asarray(offsets, float))[:, None]
    cdf = 0.5 * (1 + erf((o + k * L) / l))                  # edge k of terrace k (offsets x edges)
    P = np.diff(np.concatenate([cdf, np.ones((len(o), 1))], axis=1), axis=1)   # weight of terrace k
    return np.abs(P @ np.exp(-1j * theta * k))


def exact_gaussian_yield(l, miscut_deg, r_min, n_offsets=4000):
    """Exact yield for a circular Gaussian dot over a regular staircase at a uniformly random position: the
    fraction of offsets within one terrace for which |R| >= r_min (the pattern repeats every terrace)."""
    from .valley import STEP
    L = STEP / np.tan(np.radians(miscut_deg))
    offsets = (np.arange(n_offsets) + 0.5) / n_offsets * L
    return float(np.mean(gaussian_staircase_R(l, miscut_deg, offsets) >= r_min))


def gaussian_yield(lx, ly, miscut_deg, r_min, n_dir=36, n_off=400):
    """Exact yield for an elliptical Gaussian dot (|psi|^2 ~ exp(-x^2/lx^2 - y^2/ly^2)) over a regular staircase at
    a random position and in a random direction. Across steps running at angle phi the dot looks like a 1D Gaussian
    of width l(phi) = sqrt(lx^2 cos^2 phi + ly^2 sin^2 phi), so the yield is a quadrature over phi and offset."""
    from .valley import STEP
    L = STEP / np.tan(np.radians(miscut_deg))
    offs = (np.arange(n_off) + 0.5) / n_off * L
    phis = (np.arange(n_dir) + 0.5) / n_dir * (np.pi / 2)        # symmetric under phi -> -phi and pi - phi
    ok = [np.mean(gaussian_staircase_R(np.sqrt((lx * np.cos(p)) ** 2 + (ly * np.sin(p)) ** 2), miscut_deg, offs) >= r_min)
          for p in phis]
    return float(np.mean(ok))
