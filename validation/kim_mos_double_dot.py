"""Validation against a measured device:

    D. Kim, T. M. Hazard, A. A. Houck, S. A. Lyon, "A low disorder Metal-Oxide-Silicon double quantum dot",
    arXiv:1810.06516 (Princeton).

Measured (left dot, first electron): charging energy 7.6 meV (right dot 7.9 meV), plunger lever arm
0.067 meV/mV (right dot 0.059), first orbital excitation 1.2 meV.

Stack from the paper: p-type (100) Si; 30 nm thermal SiO2; 40 nm n+ poly-Si depletion gates leaving an
80 nm wide channel; ALD Al2O3 (200 cycles); 50 nm wide Al gates in two layers; lithographic dot 50 x 80 nm.

Assumptions (not stated in the text; each is varied below to show how much it matters):
  ALD Al2O3 thickness 22 nm (200 cycles at ~1.1 A/cycle), eps_Al2O3 = 9
  Al gate thickness 40 nm; 10 nm gaps between neighbouring Al gates along the channel
  gate order along the channel: source | TL | PL | TM | PR | TR | drain
  the dot = an elliptical electron puddle 50 x 80 nm, 2.5-5 nm below the interface
  source and drain reservoirs = electron gas under the source/drain gates, beyond the outer barriers
"""
import sys, time, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from qubitfoundry.capacitance import Box3D, capacitance_matrix, dot_figures
from qubitfoundry.units import EPS_SI, EPS_SIO2, HBAR2_2M0, M_T_SI

MEASURED = dict(E_C=(7.6, 7.9), lever_PL=0.067, lever_PR=0.059, E_orb=1.2)


def build(h=5.0, t_ald=22.0, eps_ald=9.0, gap=10.0, dot_a=25.0, dot_b=40.0, t_al=40.0, t_ox=30.0, t_poly=40.0,
          chan=80.0, wg=50.0):
    zmax = t_ox + t_poly + t_ald + t_al + 20
    box = Box3D(-260, 260, -160, 160, -50, zmax, h)
    X, Y, Z = box.X, box.Y, box.Z
    inchan = np.abs(Y) < chan / 2
    eps = np.ones(box.shape)
    eps[Z < 0] = EPS_SI
    eps[(Z >= 0) & (Z < t_ox)] = EPS_SIO2
    z_poly_top = t_ox + t_poly
    # ALD lines the channel floor and covers the poly
    ald_chan = inchan & (Z >= t_ox) & (Z < t_ox + t_ald)
    ald_poly = ~inchan & (Z >= z_poly_top) & (Z < z_poly_top + t_ald)
    eps[ald_chan | ald_poly] = eps_ald
    poly = ~inchan & (Z >= t_ox) & (Z < z_poly_top)
    # Al gates: in the channel they sit on the ALD; over the poly they step up
    al_band = (inchan & (Z >= t_ox + t_ald) & (Z < t_ox + t_ald + t_al)) | \
              (~inchan & (Z >= z_poly_top + t_ald) & (Z < z_poly_top + t_ald + t_al))
    p = wg + gap
    centres = dict(TL=-p, PL=0.0, TM=p, PR=2 * p, TR=3 * p)
    cond = {}
    for n, c in centres.items():
        cond[n] = al_band & (np.abs(X - c) <= wg / 2)
    src_edge, drn_edge = -p - wg / 2 - gap, 3 * p + wg / 2 + gap
    cond['source_gate'] = al_band & (X < src_edge)
    cond['drain_gate'] = al_band & (X > drn_edge)
    cond['poly'] = poly
    sheet = (Z < 0) & (Z >= -h)                         # one cell layer just below the interface
    cond['source'] = sheet & inchan & (X < src_edge)
    cond['drain'] = sheet & inchan & (X > drn_edge)
    cond['dot'] = sheet & ((X / dot_a)**2 + (Y / dot_b)**2 <= 1.0)
    cond['dot_R'] = sheet & (((X - 2 * p) / dot_a)**2 + (Y / dot_b)**2 <= 1.0)
    return box, eps, cond


def run(**kw):
    t = time.time()
    box, eps, cond = build(**kw)
    names, C = capacitance_matrix(box, eps, cond)
    f = dot_figures(names, C, 'dot')
    return dict(params=kw, cells=int(np.prod(box.shape)), seconds=round(time.time() - t, 1),
                E_C_meV=round(f['E_C'], 3), C_sigma_aF=round(f['C_sigma'], 3),
                lever=dict((k, round(v, 4)) for k, v in sorted(f['lever'].items(), key=lambda kv: -kv[1])))


def orbital_hard_wall(a=50.0, b=80.0):
    """Lower bound on the orbital spacing: a hard-wall box of the lithographic size (meV)."""
    t = HBAR2_2M0 / M_T_SI
    E = lambda nx, ny: t * np.pi**2 * (nx**2 / a**2 + ny**2 / b**2)
    return E(1, 2) - E(1, 1), E(2, 1) - E(1, 1)


if __name__ == '__main__':
    h = float(sys.argv[1]) if len(sys.argv) > 1 else 5.0
    out = dict(measured=MEASURED, orbital_hard_wall_meV=[round(v, 3) for v in orbital_hard_wall()], runs=[])
    cases = [dict(h=h)]
    if '--sweep' in sys.argv:
        cases += [dict(h=h, t_ald=15.0), dict(h=h, t_ald=30.0), dict(h=h, eps_ald=7.0), dict(h=h, gap=0.0),
                  dict(h=h, gap=20.0), dict(h=h, dot_a=20.0, dot_b=32.0), dict(h=h, dot_a=30.0, dot_b=48.0)]
    for c in cases:
        r = run(**c)
        out['runs'].append(r)
        print(json.dumps(r), flush=True)
    print(json.dumps({k: out[k] for k in ('measured', 'orbital_hard_wall_meV')}))
