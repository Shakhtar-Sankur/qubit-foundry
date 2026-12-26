"""Qubit Yield Designer, phase 3b: robust double dots.

For two geometries at equal drive (voltages scaled so the left dot's first excited orbital is 4 meV; scales from
yield_fair.py): the Princeton stack (gates 52 nm above the interface, 50 nm gates, 80 nm channel) and the best thin
stack (12 nm, 20 nm gates, 40 nm channel). For each:
  1. tune the middle barrier so the tunnel coupling t is 30 µeV (plungers equal);
  2. lithography: change all gaps and all barrier widths by -2, 0, +2 nm at the same voltages and record t;
  3. valley yield of the pair: both dots keep more than half of E_VS,flat, with both dots seeing the same random
     staircase (0.2 deg miscut, 300 layouts), so the correlation between neighbouring dots is included.
Design study, not a validation.
"""
import sys, json, itertools
import numpy as np
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from qubitfoundry.layouts import potential, nominal, device_grid, dot_states, centres
from qubitfoundry.doubledot import tunnel_coupling, detuning_potential
from qubitfoundry.yielddesign import StepEnsemble, crop_dot

T_TARGET = 0.030                                   # meV


def scale_for(d):
    for l in open(__file__.rsplit('/', 1)[0] + '/results/yield_fair.jsonl'):
        r = json.loads(l)
        if r['target_orbital_meV'] == 4.0 and r['d_al_nm'] == d and 'scale' in r:
            return r['scale']


def setup(d, w, chan, gap=10.0, wb=None, h=1.0):
    wb = w if wb is None else wb
    lay = dict(w_plunger=w, w_barrier=wb, gap=gap)
    g = device_grid(h=h, **lay)
    c = centres(**lay)
    return g, lay, dict(d_al=d, d_poly=d * 30 / 52, **lay), (c['PL'], c['PR'])


def t_of(d, w, chan, s, vtm, gap=10.0, wb=None):
    g, lay, gm, cen = setup(d, w, chan, gap, wb)
    U = s * potential(g, nominal(PR=1000.0, TM=vtm), chan, **gm); U -= U.min()
    return tunnel_coupling(g, U, cen, eps_window=3.0)[0]


def tune(d, w, chan, s, lo=300.0, hi=1000.0):
    """Middle-barrier voltage (nominal mV, before scaling) giving t = T_TARGET; log t rises with V_TM."""
    def lt(v):
        try: return np.log(t_of(d, w, chan, s, v) / T_TARGET)
        except ValueError: return 5.0                       # merged dots: coupling too large
    a, b = lo, hi
    fa, fb = lt(a), lt(b)
    if fa > 0 or fb < 0: raise RuntimeError(f'target t not bracketed: {fa}, {fb}')
    for _ in range(18):
        m = 0.5 * (a + b); fm = lt(m)
        if fm < 0: a = m
        else: b = m
        if b - a < 0.05: break
    return 0.5 * (a + b)


def pair_yield(d, w, chan, s, vtm, n=300):
    g, lay, gm, cen = setup(d, w, chan, h=0.5)
    U = s * potential(g, nominal(PR=1000.0, TM=vtm), chan, **gm); U -= U.min()
    D = detuning_potential(g, cen)
    ens = StepEnsemble(n, seed=21, miscut_deg=0.2)
    Rs = []
    for side, eps in (('left', -2.0), ('right', 2.0)):     # detune to localise each dot
        _, _, psi = dot_states(g, U + eps * D, side, **lay)
        gc, pc = crop_dot(g, psi)
        Rs.append(ens.reduction(gc, pc))
    RL, RR = Rs
    return dict(left=round(float(np.mean(RL >= 0.5)), 3), right=round(float(np.mean(RR >= 0.5)), 3),
                both=round(float(np.mean((RL >= 0.5) & (RR >= 0.5))), 3),
                correlation=round(float(np.corrcoef(RL, RR)[0, 1]), 3))


if __name__ == '__main__':
    for name, (d, w, chan) in (('Princeton stack', (52.0, 50.0, 80.0)), ('thin stack', (12.0, 20.0, 40.0))):
        s = scale_for(d)
        vtm = tune(d, w, chan, s)
        rows = []
        for dg, dw in itertools.product((-2.0, 0.0, 2.0), (-2.0, 0.0, 2.0)):
            try: t = t_of(d, w, chan, s, vtm, gap=10.0 + dg, wb=w + dw)
            except ValueError: t = float('nan')
            rows.append(dict(d_gap_nm=dg, d_barrier_nm=dw, t_ueV=round(1000 * t, 3)))
        ts = np.array([r['t_ueV'] for r in rows])
        out = dict(design=name, d_al_nm=d, w_nm=w, channel_nm=chan, scale=s, V_TM_nominal_mV=round(vtm, 2),
                   V_TM_applied_mV=round(s * vtm, 1), lithography=rows,
                   t_min_max_ueV=[float(np.nanmin(ts)), float(np.nanmax(ts))],
                   t_spread_factor=round(float(np.nanmax(ts) / np.nanmin(ts)), 2),
                   frac_t_in_10_100_ueV=round(float(np.mean((ts >= 10) & (ts <= 100))), 3),
                   valley_pair_0p2deg=pair_yield(d, w, chan, s, vtm))
        print(json.dumps(out), flush=True)
