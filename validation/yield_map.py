"""Qubit Yield Designer, phase 1: the valley-splitting yield map.

Yield = fraction of fabricated dots that keep at least r_min of the flat-interface valley splitting, over regular
step staircases at a random position and direction (substrate miscut), for elliptical harmonic dots of rms size
sx x sy (l = sqrt(2) * rms). Computed exactly (qubitfoundry.yielddesign.gaussian_yield).

Cross-check: the real left dot of the Princeton layout (valley_design.py, screened gates, calibrated voltages: rms
12.67 x 9.30 nm, Monte Carlo over 400 staircases at 0.2 deg) kept more than half of E_VS,flat in 64.5% of layouts; the
Gaussian with the same rms gives the value printed as 'gaussian_equivalent'.
"""
import sys, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from qubitfoundry.yielddesign import gaussian_yield

R_MIN = 0.5
print(json.dumps(dict(check='princeton_left_dot', miscut_deg=0.2, monte_carlo_real_dot=0.645,
                      gaussian_equivalent=round(gaussian_yield(12.67 * 2**0.5, 9.30 * 2**0.5, 0.2, R_MIN), 3))), flush=True)
for miscut in (0.05, 0.1, 0.2, 0.3, 0.5):
    for sx in (4, 6, 8, 12, 16):
        for aspect in (1.0, 2.0, 3.0):
            y = gaussian_yield(sx * 2**0.5, aspect * sx * 2**0.5, miscut, R_MIN)
            print(json.dumps(dict(miscut_deg=miscut, rms_x_nm=sx, rms_y_nm=sx * aspect, aspect=aspect, yield_r_half=round(y, 3))), flush=True)
