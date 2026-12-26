"""Design workflow on a known layout: tunnel coupling and exchange of a silicon MOS double dot versus the middle
barrier gate. This is a design demonstration, not a validation: the layout is the Princeton device used in
kim_mos_double_dot.py (arXiv:1810.06516), but that paper does not report tunnel coupling, so the numbers here
are predictions.

Electrostatics: closed-form potentials of the rectangular gates (Davies, Larkin and Sukhorukov 1995) at the
Si/SiO2 interface, poly-Si screening gates 30 nm above it (on the oxide), Al gates 52 nm above it (oxide + ALD).
Single-electron regime, no self-consistent charge; uniform dielectric for the gate potentials.

Outputs, for each middle-barrier voltage V_TM:
  t      tunnel coupling from the minimum anticrossing gap (qubitfoundry.doubledot)
  J      singlet-triplet exchange at zero detuning from full CI of two electrons (qubitfoundry.quantum)
"""
import sys, json, time
import numpy as np
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from qubitfoundry.electrostatics import Gate, gate_potential
from qubitfoundry.quantum import Grid2D, exchange
from qubitfoundry.doubledot import tunnel_coupling

D_POLY, D_AL = 30.0, 52.0          # gate-to-interface distances (nm): oxide; oxide + ALD Al2O3
W, GAP = 50.0, 10.0                 # Al gate width and gap along the channel (nm)
CHAN = 80.0                         # channel width between the poly screening gates (nm)
P = W + GAP
X_L, X_R = 0.0, 2 * P               # dot centres under PL and PR


def potential(g, V):
    """Electron potential energy (meV) at the interface for gate voltages V (mV)."""
    al = lambda name, c: Gate(name, c - W / 2, c + W / 2, -400, 400, V[name])
    gates_al = [al('TL', -P), al('PL', 0.0), al('TM', P), al('PR', 2 * P), al('TR', 3 * P)]
    poly = [Gate('polyN', -2000, 2000, CHAN / 2, 2000, V['poly']), Gate('polyS', -2000, 2000, -2000, -CHAN / 2, V['poly'])]
    phi = gate_potential(g.X, g.Y, D_AL, gates_al) + gate_potential(g.X, g.Y, D_POLY, poly)
    return -phi                     # an electron's energy is -e*phi; 1 mV -> 1 meV


def run(v_tm_list, h=1.0, n_orb=24):
    x = np.arange(-110, 2 * P + 110 + 1e-9, h)
    y = np.arange(-60, 60 + 1e-9, h)
    g = Grid2D(x, y)
    base = dict(TL=500.0, PL=1000.0, TM=700.0, PR=1000.0, TR=500.0, poly=0.0)
    rows = []
    for vtm in v_tm_list:
        V = dict(base, TM=float(vtm))
        U = potential(g, V)
        U = U - U.min()
        t0 = time.time()
        barrier = float(U[np.argmin(np.abs(x - P)), np.argmin(np.abs(y))])
        try:
            t, eps0 = tunnel_coupling(g, U, (X_L, X_R), eps_window=2.0)
        except ValueError as e:
            rows.append(dict(V_TM_mV=vtm, merged=True, barrier_meV=round(barrier, 3), note=str(e)))
            print(json.dumps(rows[-1]), flush=True); continue
        J, info = exchange(g, U, n_orb=n_orb, soft=2.0)
        rows.append(dict(V_TM_mV=vtm, t_ueV=round(1000 * t, 4), J_ueV=round(1000 * J, 5),
                         J_MHz=round(1000 * J * 241.799, 3), barrier_meV=round(barrier, 3),
                         orbital_meV=round(float(info['E1'][2] - info['E1'][0]), 3), seconds=round(time.time() - t0, 1)))
        print(json.dumps(rows[-1]), flush=True)
    return rows


if __name__ == '__main__':
    v = [float(a) for a in sys.argv[1:]] or [650, 675, 700, 725, 750, 775, 800]
    rows = run(v)
    ok = [r for r in rows if not r.get('merged')]
    lt = np.log([r['t_ueV'] for r in ok]); vv = np.array([r['V_TM_mV'] for r in ok])
    slope = np.polyfit(vv, lt, 1)[0]
    print(json.dumps(dict(dln_t_per_mV=round(float(slope), 5), mV_per_decade_t=round(float(np.log(10) / slope), 1))))
