"""Valley splitting on the Princeton layout: how much do atomic steps at the Si/SiO2 interface cut it?

Design demonstration, not a validation. The left dot of the Princeton silicon MOS double dot (arXiv:1810.06516,
layout as in double_dot_design.py) is formed with PL = 1000 mV, TL = TR = 500 mV, TM = 650 mV, PR detuned so the
electron sits in the left dot. For that dot we compute

  F      the vertical gate field at the interface averaged over the dot (closed-form gate potentials,
         uniform dielectric, no depletion charge);
  |R|    the step reduction factor of the intervalley coupling for many random step layouts:
         regular staircases from substrate miscuts of 0.05-0.5 degrees in random directions and positions,
         and randomly spaced monolayer steps (mean terrace 25-200 nm) with meandering edges.

E_VS = E_VS,flat(F) * |R|. The flat-interface value is not computed here; |R| needs no fitted parameter.
"""
import sys, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from qubitfoundry.electrostatics import Gate
from qubitfoundry.quantum import Grid2D, single_particle
from qubitfoundry.valley import step_factor, staircase, random_terraces, interface_field, dot_field, THETA

D_POLY, D_AL, W, GAP, CHAN = 30.0, 52.0, 50.0, 10.0, 80.0
P = W + GAP
V = dict(TL=500.0, PL=1000.0, TM=650.0, PR=980.0, TR=500.0, poly=0.0)


def gates():
    al = lambda n, c: Gate(n, c - W / 2, c + W / 2, -400, 400, V[n])
    return ([al('TL', -P), al('PL', 0.0), al('TM', P), al('PR', 2 * P), al('TR', 3 * P)],
            [Gate('polyN', -2000, 2000, CHAN / 2, 2000, V['poly']), Gate('polyS', -2000, 2000, -2000, -CHAN / 2, V['poly'])])


def main(n_real=400, seed=1):
    h = 0.5
    x = np.arange(-70, 70 + 1e-9, h); y = np.arange(-50, 50 + 1e-9, h)
    g = Grid2D(x, y)
    from qubitfoundry.electrostatics import gate_potential
    al, poly = gates()
    phi = gate_potential(g.X, g.Y, D_AL, al) + gate_potential(g.X, g.Y, D_POLY, poly)
    U = -phi; U -= U.min()
    E, psi = single_particle(g, U, n_states=2)
    psi0 = psi[0]
    rho = np.abs(psi0) ** 2
    xc, yc = float(np.sum(rho * g.X) * g.dA), float(np.sum(rho * g.Y) * g.dA)
    sx = float(np.sqrt(np.sum(rho * (g.X - xc) ** 2) * g.dA)); sy = float(np.sqrt(np.sum(rho * (g.Y - yc) ** 2) * g.dA))
    F = interface_field(g.X, g.Y, D_AL, al) + interface_field(g.X, g.Y, D_POLY, poly)
    Fdot = dot_field(g, psi0, F)
    print(json.dumps(dict(dot_centre_nm=[round(xc, 2), round(yc, 2)], dot_rms_nm=[round(sx, 2), round(sy, 2)],
                          orbital_meV=round(float(E[1] - E[0]), 3), field_MV_per_m=round(Fdot, 2))), flush=True)
    rng = np.random.default_rng(seed)
    for miscut in (0.05, 0.1, 0.2, 0.3, 0.5):
        R = [abs(step_factor(g, psi0, staircase(miscut, rng.uniform(0, 360), rng.uniform(-500, 500)))) for _ in range(n_real)]
        R = np.array(R)
        print(json.dumps(dict(steps='miscut', miscut_deg=miscut, median_R=round(float(np.median(R)), 3),
                              p10_R=round(float(np.percentile(R, 10)), 3), frac_R_above_half=round(float(np.mean(R > 0.5)), 3))), flush=True)
    for mean in (200.0, 100.0, 50.0, 25.0):
        R = [abs(step_factor(g, psi0, random_terraces(400.0, mean, rng, rng.uniform(0, 360), meander=5.0, meander_len=20.0)))
             for _ in range(n_real)]
        R = np.array(R)
        print(json.dumps(dict(steps='random', mean_terrace_nm=mean, median_R=round(float(np.median(R)), 3),
                              p10_R=round(float(np.percentile(R, 10)), 3), frac_R_above_half=round(float(np.mean(R > 0.5)), 3))), flush=True)


if __name__ == '__main__':
    main()
