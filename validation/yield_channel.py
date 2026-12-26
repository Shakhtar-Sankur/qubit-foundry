"""Qubit Yield Designer: does narrowing the Princeton channel help? Real-dot valley-splitting yield (Monte Carlo over
300 staircases at 0.2 deg miscut, same layouts for every design) as the gap between the screening gates changes, at
the nominal voltages, full-device grid. Design demonstration, not a validation."""
import sys, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from valley_design import dot
from qubitfoundry.yielddesign import StepEnsemble, dot_yield, gaussian_yield

ens = StepEnsemble(300, seed=11, miscut_deg=0.2)
for chan in (80.0, 60.0, 50.0, 40.0):
    d = dot(chan=chan)
    R = ens.reduction(d['grid'], d['psi'])
    yv, se = dot_yield(R, r_min=0.5)
    sx, sy = d['rms']
    print(json.dumps(dict(channel_nm=chan, dot_rms_nm=[round(sx, 2), round(sy, 2)], orbital_meV=round(d['orbital'], 3),
                          yield_r_half=round(yv, 3), stderr=round(se, 3), median_R=round(float(np.median(R)), 3),
                          gaussian_equivalent=round(gaussian_yield(sx * 2**0.5, sy * 2**0.5, 0.2, 0.5), 3))), flush=True)
