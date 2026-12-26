"""Valley splitting on the Princeton layout: how much do atomic steps at the Si/SiO2 interface cut it?

Design demonstration, not a validation. The left dot of the Princeton silicon MOS double dot (arXiv:1810.06516) in
the screened-gate model of qubitfoundry.layouts, with voltages scaled so its first excited orbital is the measured
1.2 meV. For that dot we compute |R|, the step reduction factor of the intervalley coupling, for many random step
layouts: regular staircases from substrate miscuts of 0.05-0.5 degrees in random directions and positions, and
randomly spaced monolayer steps (mean terrace 25-200 nm) with meandering edges.

E_VS = E_VS,flat * |R|. |R| needs no fitted parameter; E_VS,flat is not computed here.
"""
import sys, json
import numpy as np
sys.path.insert(0, __file__.rsplit('/validation', 1)[0])
from qubitfoundry.quantum import Grid2D, single_particle
from qubitfoundry.layouts import potential, calibrated
from qubitfoundry.valley import step_factor, staircase, random_terraces


def left_dot(h=0.5):
    x = np.arange(-70, 70 + 1e-9, h); y = np.arange(-50, 50 + 1e-9, h)
    g = Grid2D(x, y)
    U = potential(g, calibrated()); U -= U.min()
    E, psi = single_particle(g, U, n_states=2)
    return g, E, psi[0]


def main(n_real=400, seed=1):
    g, E, psi0 = left_dot()
    rho = np.abs(psi0) ** 2
    xc, yc = float(np.sum(rho * g.X) * g.dA), float(np.sum(rho * g.Y) * g.dA)
    sx = float(np.sqrt(np.sum(rho * (g.X - xc) ** 2) * g.dA)); sy = float(np.sqrt(np.sum(rho * (g.Y - yc) ** 2) * g.dA))
    print(json.dumps(dict(dot_centre_nm=[round(xc, 2), round(yc, 2)], dot_rms_nm=[round(sx, 2), round(sy, 2)],
                          orbital_meV=round(float(E[1] - E[0]), 3))), flush=True)
    rng = np.random.default_rng(seed)
    for miscut in (0.05, 0.1, 0.2, 0.3, 0.5):
        R = np.array([abs(step_factor(g, psi0, staircase(miscut, rng.uniform(0, 360), rng.uniform(-500, 500)), oversample=4)) for _ in range(n_real)])
        print(json.dumps(dict(steps='miscut', miscut_deg=miscut, median_R=round(float(np.median(R)), 3),
                              p10_R=round(float(np.percentile(R, 10)), 3), frac_R_above_half=round(float(np.mean(R > 0.5)), 3))), flush=True)
    for mean in (200.0, 100.0, 50.0, 25.0):
        R = np.array([abs(step_factor(g, psi0, random_terraces(400.0, mean, rng, rng.uniform(0, 360), meander=5.0, meander_len=20.0), oversample=4))
                      for _ in range(n_real)])
        print(json.dumps(dict(steps='random', mean_terrace_nm=mean, median_R=round(float(np.median(R)), 3),
                              p10_R=round(float(np.percentile(R, 10)), 3), frac_R_above_half=round(float(np.mean(R > 0.5)), 3))), flush=True)


if __name__ == '__main__':
    main()
