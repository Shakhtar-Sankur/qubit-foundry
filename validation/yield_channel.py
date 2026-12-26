"""Qubit Yield Designer, phase 1 design step on the real gate model: narrow the Princeton channel to make the dot
rounder, and measure the valley-splitting yield of the real dot (Monte Carlo over 300 staircases at 0.2 deg miscut,
same layouts for every design). Screened-gate model and calibrated voltages from qubitfoundry.layouts; only the gap between the poly
screening gates (channel width) changes. Design demonstration, not a validation."""
import sys, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from qubitfoundry.quantum import Grid2D, single_particle
from qubitfoundry.layouts import potential, calibrated
from qubitfoundry.yielddesign import StepEnsemble, dot_yield, gaussian_yield

ens = StepEnsemble(300, seed=11, miscut_deg=0.2)
h = 0.5
x = np.arange(-70, 70 + 1e-9, h); y = np.arange(-50, 50 + 1e-9, h)
g = Grid2D(x, y)
for chan in (80.0, 60.0, 50.0, 40.0):
    U = potential(g, calibrated(), chan); U -= U.min()
    E, psi = single_particle(g, U, n_states=2); p0 = psi[0]; rho = np.abs(p0) ** 2
    xc = np.sum(rho * g.X) * g.dA; yc = np.sum(rho * g.Y) * g.dA
    sx = float(np.sqrt(np.sum(rho * (g.X - xc) ** 2) * g.dA)); sy = float(np.sqrt(np.sum(rho * (g.Y - yc) ** 2) * g.dA))
    R = ens.reduction(g, p0)
    yv, se = dot_yield(R, r_min=0.5)
    print(json.dumps(dict(channel_nm=chan, dot_rms_nm=[round(sx, 2), round(sy, 2)], orbital_meV=round(float(E[1] - E[0]), 3),
                          yield_r_half=round(yv, 3), stderr=round(se, 3), median_R=round(float(np.median(R)), 3),
                          gaussian_equivalent=round(gaussian_yield(sx * 2**0.5, sy * 2**0.5, 0.2, 0.5), 3))), flush=True)
