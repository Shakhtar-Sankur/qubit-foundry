"""Qubit Yield Designer, phase 3a: compare gate geometries at equal drive.

Phase 2 held the voltages fixed, which gives thinner stacks a stronger confinement. Here every geometry gets its own
voltage scale s (all gates scaled together) chosen so the left dot's first excited orbital equals a target (4 and 8
meV). Reported per design: s, the plunger voltage s * 1000 mV, a rough oxide field s * 1000 mV / gate distance, the dot
size and the valley-splitting yield at 0.2 and 0.3 deg miscut (exact elliptical-Gaussian estimate). Design study, not a
validation; uniform dielectric, no electron layer.
"""
import sys, json
import numpy as np
from scipy.optimize import brentq
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from qubitfoundry.layouts import potential, nominal, device_grid, left_dot
from qubitfoundry.yielddesign import gaussian_yield, crop_dot

DESIGNS = [(52.0, 50.0, 80.0), (40.0, 50.0, 60.0), (30.0, 50.0, 40.0), (20.0, 30.0, 40.0), (12.0, 20.0, 40.0)]


def geom(d, w): return dict(w_plunger=w, w_barrier=w, gap=10.0, d_al=d, d_poly=d * 30 / 52)


def scaled_dot(d, w, chan, s, h=0.5):
    gm = geom(d, w); lay = {k: gm[k] for k in ('w_plunger', 'w_barrier', 'gap')}
    g = device_grid(h=h, **lay)
    U = s * potential(g, nominal(), chan, **gm); U -= U.min()
    E0, E1, psi0, _ = left_dot(g, U, **lay)
    return g, E1 - E0, psi0


def solve_scale(d, w, chan, target):
    f = lambda s: scaled_dot(d, w, chan, s)[1] - target
    grid = np.geomspace(0.05, 20, 25)
    vals = []
    for s in grid:
        try: vals.append(f(s))
        except ValueError: vals.append(np.nan)
    for a, b, fa, fb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]):     # largest-s bracket: a well-formed dot
        pass
    br = [(a, b) for a, b, fa, fb in zip(grid[:-1], grid[1:], vals[:-1], vals[1:]) if np.isfinite(fa) and np.isfinite(fb) and fa * fb < 0]
    if not br: return None
    a, b = br[-1]
    return brentq(f, a, b, xtol=1e-4)


if __name__ == '__main__':
    for target in (4.0, 8.0):
        for d, w, chan in DESIGNS:
            s = solve_scale(d, w, chan, target)
            row = dict(target_orbital_meV=target, d_al_nm=d, w_plunger_nm=w, channel_nm=chan)
            if s is None:
                print(json.dumps(dict(row, note='target orbital not reachable')), flush=True); continue
            g, orb, psi = scaled_dot(d, w, chan, s)
            rho = np.abs(psi) ** 2; xc = np.sum(rho * g.X) * g.dA; yc = np.sum(rho * g.Y) * g.dA
            sx = float(np.sqrt(np.sum(rho * (g.X - xc) ** 2) * g.dA)); sy = float(np.sqrt(np.sum(rho * (g.Y - yc) ** 2) * g.dA))
            row.update(scale=round(s, 4), plunger_mV=round(1000 * s, 1), oxide_field_MV_per_cm=round(10 * s * 1000 / d / 1000, 3),
                       orbital_meV=round(orb, 3), dot_rms_nm=[round(sx, 2), round(sy, 2)],
                       yield_0p2=round(gaussian_yield(sx * 2**0.5, sy * 2**0.5, 0.2, 0.5), 3),
                       yield_0p3=round(gaussian_yield(sx * 2**0.5, sy * 2**0.5, 0.3, 0.5), 3))
            print(json.dumps(row), flush=True)
