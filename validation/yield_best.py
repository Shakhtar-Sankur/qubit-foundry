"""Qubit Yield Designer phase 2 checks on the best geometry from yield_geometry.py (gates 12 nm above the interface,
20 nm plungers and barriers, 10 nm gaps, 40 nm channel, nominal voltages):
  1. Monte Carlo on the real dot (300 staircases, same seeds as yield_channel.py) against the exact Gaussian estimate;
  2. robustness: the exact-Gaussian yield when the plunger/barrier width and the channel width are off by +-2 nm."""
import sys, json, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from valley_design import dot
from qubitfoundry.yielddesign import StepEnsemble, dot_yield, gaussian_yield

def geom(w, d=12.0): return dict(w_plunger=w, w_barrier=w, gap=10.0, d_al=d, d_poly=d * 30 / 52)
d = dot(geom(20.0), 40.0)
sx, sy = d['rms']
for m in (0.2, 0.3):
    R = StepEnsemble(300, seed=11, miscut_deg=m).reduction(d['grid'], d['psi'])
    yv, se = dot_yield(R, r_min=0.5)
    print(json.dumps(dict(check='monte_carlo_real_dot', miscut_deg=m, yield_r_half=round(yv, 3), stderr=round(se, 3),
                          gaussian_equivalent=round(gaussian_yield(sx * 2**0.5, sy * 2**0.5, m, 0.5), 3))), flush=True)
for w, chan in itertools.product((18.0, 20.0, 22.0), (38.0, 40.0, 42.0)):
    e = dot(geom(w), chan); a, b = e['rms']
    print(json.dumps(dict(check='lithography', w_plunger_nm=w, channel_nm=chan, dot_rms_nm=[round(a, 2), round(b, 2)], orbital_meV=round(e['orbital'], 3),
                          yield_0p2=round(gaussian_yield(a * 2**0.5, b * 2**0.5, 0.2, 0.5), 3), yield_0p3=round(gaussian_yield(a * 2**0.5, b * 2**0.5, 0.3, 0.5), 3))), flush=True)
