"""Qubit Yield Designer, phase 2: which gate geometry keeps the valley splitting in the most dots?

Design study, not a validation. Gate pattern of the Princeton device (barrier, plunger, barrier, plunger, barrier
across a channel between screening gates; qubitfoundry.layouts) with the nominal voltages held fixed (no design
gets a larger drive), varying
  d_al       distance of the aluminium gates above the interface (52 nm in the Princeton stack; thin stacks with
             about 8 nm SiO2 and a few nm of AlOx put gates 10-15 nm away); screening gates at 30/52 of that;
  w_plunger  plunger (and barrier) width, 20-50 nm, 10 nm gaps;
  chan       channel width between the screening gates.
For each design: the left dot's rms size, first excited orbital, and the valley-splitting yield (fraction of dots
keeping more than half of E_VS,flat over regular staircases in random position and direction) at 0.2 and 0.3 deg
miscut, from the exact elliptical-Gaussian formula (checked against Monte Carlo on real dots: 64.5% vs 66% for the
Princeton dot). Grid covers all five gates; the orbital is taken from states localised in the left dot. Designs whose dot is
not under the left plunger are marked invalid.
"""
import sys, json, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from valley_design import dot
from qubitfoundry.layouts import centres
from qubitfoundry.yielddesign import gaussian_yield


def evaluate(d_al, w, chan):
    geom = dict(w_plunger=w, w_barrier=w, gap=10.0, d_al=d_al, d_poly=d_al * 30 / 52)
    row = dict(d_al_nm=d_al, w_plunger_nm=w, channel_nm=chan)
    try:
        d = dot(geom, chan)
    except ValueError as e:
        return dict(row, valid=False, note=str(e))
    (xc, yc), (sx, sy) = d['centre'], d['rms']
    c = centres(w, w, 10.0)
    row.update(dot_centre_x_nm=round(xc, 2), dot_rms_nm=[round(sx, 2), round(sy, 2)], orbital_meV=round(d['orbital'], 3),
               valid=bool(abs(xc) < (c['TM'] - c['PL']) / 2))
    for m in (0.2, 0.3):
        row[f'yield_{m}deg'] = round(gaussian_yield(sx * 2**0.5, sy * 2**0.5, m, 0.5), 3)
    return row


if __name__ == '__main__':
    for d_al, w, chan in itertools.product((12.0, 20.0, 30.0, 40.0, 52.0), (20.0, 30.0, 40.0, 50.0), (40.0, 60.0, 80.0)):
        print(json.dumps(evaluate(d_al, w, chan)), flush=True)
