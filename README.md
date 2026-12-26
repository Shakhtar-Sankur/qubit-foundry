# Qubit Foundry

An open design tool for silicon quantum-dot spin qubits: from the nanoscale gate layout of a chip to the numbers a qubit
designer needs.

```
gate layout (nm) + voltages  ->  potential in the silicon  ->  electron states  ->  qubit parameters
```

Silicon quantum dots are one of the leading routes to a large quantum computer, because they are made with the same
processes as ordinary chips. Designing one means choosing gate shapes tens of nanometres wide and the voltages on them,
then predicting where the electrons sit and how strongly they interact. Commercial tools do this (QTCAD, nextnano);
open tools cover parts of it (Kwant for transport, QDarts and QDsim at the charge-diagram level, Sandia's QCAD as a
finite-element framework). Qubit Foundry aims to be a small, readable, pip-installable tool that covers the whole chain
and is checked against exact results and against measured devices.

## Status (December 2026)

| part | status |
|---|---|
| Gate electrostatics: closed-form potential of rectangular gates (Davies, Larkin and Sukhorukov 1995) | done, tested |
| Gate electrostatics: 3D finite-difference solve with an oxide/silicon dielectric stack | done, tested |
| Single-electron states in the interface plane (effective mass, silicon (100), m_t = 0.19 m_e) | done, tested |
| Coulomb integrals and charging energy | done |
| Two-electron exchange J by full configuration interaction (singlet/triplet) | done, tested |
| Capacitance matrix of gates, reservoirs and dot (charging energy, lever arms) | done, tested |
| Validation against a published few-electron silicon device | first device done (below) |
| Tunnel coupling and full double-dot workflow | in progress |
| GPU path for large 3D grids | planned |

## Validation: Princeton silicon MOS double dot

Device: Kim, Hazard, Houck and Lyon, [A low disorder Metal-Oxide-Silicon double quantum dot](https://arxiv.org/abs/1810.06516).
The model is built only from the published stack and layout (30 nm SiO2, 40 nm poly-Si screening gates leaving an
80 nm channel, ALD Al2O3, 50 nm Al gates, 50 x 80 nm dot). Nothing was fitted to the measurements.
Script: `validation/kim_mos_double_dot.py`; raw results: `validation/results/`.

| quantity (left dot, first electron) | Qubit Foundry, 5 nm grid | Qubit Foundry, 4 nm grid | measured |
|---|---|---|---|
| charging energy | 8.12 meV | 7.91 meV | 7.6 meV (right dot 7.9) |
| plunger lever arm | 0.060 meV/mV | 0.067 meV/mV | 0.067 meV/mV (right dot 0.059) |

Four details are not given in the paper, so they are assumed and varied (5 nm grid):

| assumption (base value) | varied to | charging energy (meV) | lever arm (meV/mV) |
|---|---|---|---|
| Al2O3 thickness (22 nm) | 15 / 30 nm | 8.10 / 8.13 | 0.083 / 0.051 |
| Al2O3 permittivity (9) | 7 | 8.17 | 0.058 |
| gap between Al gates (10 nm) | 0 / 20 nm | 7.90 / 8.25 | 0.054 / 0.067 |
| dot size (50 x 80 nm) | -20% / +20% | 10.12 / 6.59 | 0.064 / 0.055 |

The charging energy is set mainly by the dot size, the lever arm mainly by the Al2O3 thickness. Part of the change
between the 5 nm and 4 nm grids comes from how the 10 nm gate gaps fall on each grid, so the fair statement is that
the predictions fall within the range of the measurements, not that they reproduce them exactly. A single-orbital
estimate for a 50 x 80 nm hard-wall box gives 0.93 meV against the measured 1.2 meV first excitation (the real
confinement is softer at the edges and harder in the middle; this needs the gate voltages, which the paper does not give).

## Tests with exact answers

`tests/test_exact.py` checks each part against a result that is known exactly or computed independently:

| test | what it checks | result |
|---|---|---|
| `test_harmonic_levels` | 2D harmonic oscillator levels hw(n+1) with degeneracies 1, 2, 3, 4 | within 1% |
| `test_gate_far_and_near` | under a large gate the potential equals the gate voltage; far away it vanishes | pass |
| `test_analytic_vs_finite_difference` | closed-form gate potential against the 3D finite-difference solve | within 3 mV of 100 mV |
| `test_parallel_plate_capacitance` | capacitance solver against the exact parallel-plate result | exact to 1e-6 |
| `test_concentric_sphere_capacitance_converges` | sphere in a grounded shell; error must shrink as the grid is refined | 13% at h = a/3, 9% at h = a/6 |
| `test_two_electron_ci_against_exact_relative_motion` | singlet, triplet and exchange of two electrons in a harmonic trap against the separated centre-of-mass + relative-motion solution | within 0.02 meV |

Run them with `python -m pytest tests` (numpy and scipy are the only dependencies).

## Model and its limits

- Vertical motion is frozen in the lowest subband; its extent enters only through a softened Coulomb kernel.
- Valley splitting and spin-orbit coupling are not included yet.
- The closed-form electrostatics assumes a uniform dielectric and a "frozen" surface between gates; the
  finite-difference solver includes the oxide/silicon contrast.
- No disorder, interface charge or charge noise yet.

## Units

Lengths in nm, energies in meV, voltages in mV (`qubitfoundry/units.py`).

## License

MIT
