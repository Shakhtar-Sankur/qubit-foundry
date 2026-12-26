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
| Tunnel coupling from the anticrossing gap versus detuning | done, tested |
| Valley splitting: reduction by atomic interface steps, vertical gate field | done, tested (flat-interface strength is an input) |
| Double-dot design workflow (barrier gate to t and J) | done, design demonstration (below; corrected 26 Dec) |
| Qubit Yield Designer: valley-splitting yield over random interface steps | phases 1-3 done (estimator tested against an exact yield; geometry study; equal drive; double dots under lithography error) |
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

## Design demonstrations on the Princeton layout

These are not validations. The Princeton paper gives the layout but not the operating voltages, and the tunnel-coupling
papers we checked (Intel Tunnel Falls, arXiv:2607.09638; a SiMOS exchange device, arXiv:1907.08523) give voltages but
not the gate geometry, so the numbers below show what the code does on a realistic layout and are not compared with a
measurement.

Gate model (`qubitfoundry/layouts.py`): closed-form gate potentials, each aluminium gate acting on the silicon only
through the channel opening between the poly screening gates (elsewhere the screening gates lie underneath and block it),
on a grid that covers all five gates. Voltages are nominal guesses typical of silicon MOS devices: outer barriers 500 mV,
plungers 1000 mV (right plunger 980 mV where one dot is studied), middle barrier swept or 650 mV, screening gates 0 V.
The model has no electron layer or interface charge, so absolute dot sizes and vertical fields are uncertain; at these
voltages the left dot's first excited orbital is 3.8 meV, larger than the 1.2 meV excitation Kim et al. report.

Corrections, 26 December 2026: the first versions of these demonstrations held the dot by the edge of the simulation
box, first across the channel (every gate acted over the whole box) and then along it (a single-dot grid ending between
the middle barrier and the right plunger, which also invalidated a voltage calibration to 1.2 meV). They reported
exchange up to 10 GHz and other numbers that are withdrawn; everything below is from the corrected model.

### Tuning a double dot with the barrier gate

`validation/double_dot_design.py` sweeps the middle barrier V_TM (plungers equal) and computes the barrier height, the
tunnel coupling t (half the smallest gap between the two lowest states as the detuning is swept) and the exchange J
between two electrons by full configuration interaction (24 orbitals, 1 nm grid).

| V_TM (mV) | barrier (meV) | t (µeV) | J (µeV) | J/h |
|---|---|---|---|---|
| 600-660 | 15.7-10.4 | below 0.01 | below 1e-5 | - |
| 700 | 7.14 | 0.10 | below 1e-5 | - |
| 740 | 4.04 | 2.3 | 0.00001 | 3 kHz |
| 760 | 2.59 | 13.0 | 0.00022 | 54 kHz |
| 780 | 1.23 | 73.4 | 0.0032 | 0.78 MHz |
| 800 | 0 (dots merging) | 257 | 0.036 | 8.6 MHz |

![t and J versus the barrier gate](validation/results/double_dot_sweep.png)

- t grows exponentially with the barrier gate, one decade per 31 mV (d ln t / dV = 0.075 per mV), and passes through the
  range measured in real devices (Intel reports 56 to 99 µeV over 10 mV, 0.057 per mV, on its own device).
- J stays far below the simple estimate 4t^2/U: Coulomb repulsion between the two electrons dominates and keeps them apart,
  which strongly suppresses exchange in dots this soft. J is converged (24 and 36 orbitals agree within 4% at 780 mV).

### How atomic steps cut the valley splitting

A silicon spin qubit needs its two lowest valley states well separated; too small a valley splitting is one of the main
reasons silicon qubits fail. Each atomic step at the interface (one monolayer, 0.136 nm) shifts the phase of the valley
coupling by 0.84 pi, so a dot sitting over steps averages contributions that partly cancel: E_VS = E_VS,flat x |R|, with R
the dot-weighted average of the step phase (`qubitfoundry/valley.py`). |R| needs no fitted parameter and the code
reproduces the exact results for a step and for a staircase (tests below); E_VS,flat is not computed here.

`validation/valley_design.py` takes the left dot (rms 7.2 x 5.7 nm) and draws 400 random step layouts per row:

| interface steps | median abs(R) | 10th percentile | dots keeping more than half of E_VS,flat |
|---|---|---|---|
| miscut 0.05 deg (terraces 156 nm), random direction and position | 1.00 | 0.76 | 94% |
| miscut 0.1 deg (78 nm) | 1.00 | 0.62 | 92% |
| miscut 0.2 deg (39 nm) | 0.88 | 0.29 | 77% |
| miscut 0.3 deg (26 nm) | 0.66 | 0.29 | 69% |
| miscut 0.5 deg (16 nm) | 0.42 | 0.24 | 32% |
| random steps, mean terrace 200 nm, meandering edges | 1.00 | 0.89 | 98% |
| random steps, mean terrace 100 nm | 1.00 | 0.60 | 93% |
| random steps, mean terrace 50 nm | 0.99 | 0.42 | 86% |
| random steps, mean terrace 25 nm | 0.82 | 0.29 | 73% |

The spread from dot to dot is large at every miscut, which is why valley splitting varies so much between nominally
identical devices. Context, not a validation: Yang et al. (Nature Communications 4, 2069 (2013)) measured E_VS of
0.3-0.8 meV and report that flat-interface calculations exceed their values by more than 1 meV, which they attribute to
interface roughness.

## Qubit Yield Designer

Steps at the interface fall where no one controls them, so one gate design gives a spread of valley splittings across a
wafer. `qubitfoundry/yielddesign.py` scores a design by its yield: the fraction of devices whose dot keeps at least half
of the flat-interface splitting (or, for any flat-interface coefficient, a target field x |R|). Every design is scored on
the same step layouts, so differences between designs are not sampling noise.

**Phase 1: the yield estimator and the yield map.** The Monte Carlo yield is checked against an exact yield (round
harmonic dot, staircase at a random position, closed-form terrace sum) in `test_yield_estimator_against_exact`. For
elliptical dots the yield is exact (`gaussian_yield`): across steps at angle phi the dot looks like a 1D Gaussian of width
sqrt(lx^2 cos^2 phi + ly^2 sin^2 phi). For the real Princeton dot it gives 80% at 0.2 deg against 77% from Monte Carlo on
the real wavefunction.

| dot rms (nm) | 0.05 deg | 0.1 deg | 0.2 deg | 0.3 deg | 0.5 deg |
|---|---|---|---|---|---|
| 4 x 4 | 97% | 94% | 88% | 81% | 69% |
| 8 x 8 | 94% | 88% | 76% | 62% | 0% |
| 8 x 16 | 91% | 81% | 58% | 21% | 0% |
| 12 x 12 | 91% | 81% | 62% | 0% | 0% |
| 16 x 16 | 88% | 76% | 38% | 0% | 0% |
| 16 x 48 | 74% | 28% | 3% | 0% | 0% |

Small, round dots keep their valley splitting; elongated dots lose it fast (`validation/yield_map.py`).

**Phase 2: which gate geometry gives the most good dots.** `validation/yield_geometry.py` scans 60 designs of the same
gate pattern at the same nominal voltages: aluminium gates 12-52 nm above the interface (52 nm is the Princeton stack;
thin stacks with about 8 nm SiO2 put gates 10-15 nm away), plunger and barrier widths 20-50 nm (10 nm gaps), and channel
widths 40-80 nm. 51 designs form a dot under the left plunger; best of each stack:

| gate distance | plunger | channel | dot rms (nm) | orbital (meV) | yield 0.2 deg | yield 0.3 deg |
|---|---|---|---|---|---|---|
| 52 nm (Princeton) | 50 nm | 80 nm | 7.2 x 5.7 | 3.8 | 80% | 70% |
| 40 nm | 50 nm | 60 nm | 5.8 x 4.9 | 6.0 | 84% | 76% |
| 30 nm | 50 nm | 40 nm | 5.0 x 4.1 | 7.9 | 86% | 79% |
| 20 nm | 30 nm | 40 nm | 3.7 x 3.6 | 14.2 | 89% | 83% |
| 12 nm | 20 nm | 40 nm | 2.7 x 3.5 | 16.8 | 91% | 86% |

- Monte Carlo on the real dots confirms the ends of the table: the 12 nm design keeps half of E_VS,flat in 89.3 +- 1.8% of
  dots at 0.2 deg and 82.0 +- 2.2% at 0.3 deg (the Gaussian estimate is slightly optimistic at 0.3 deg); the Princeton
  dot in 77-78% at 0.2 deg (`validation/yield_best.py`, `validation/yield_channel.py`).
- Bringing the gates closer to the silicon is the strong lever; narrowing the channel of the Princeton stack alone is not
  (80 to 40 nm: 78% to 77%).
- The best design is robust to lithography: plunger or channel widths off by +-2 nm change its yield by less than 0.5
  points.
- Caveat: at equal voltages a thinner stack also confines harder (orbital 3.8 to 16.8 meV); phase 3 removes this.

**Phase 3: equal drive, and whole double dots.**

*Equal drive* (`validation/yield_fair.py`). Each geometry's voltages are scaled together until the left dot's first
excited orbital reaches the same target:

| gate distance | target orbital | plunger voltage needed | rough oxide field (MV/cm) | dot rms (nm) | yield 0.2 deg | yield 0.3 deg |
|---|---|---|---|---|---|---|
| 52 nm (Princeton) | 4 meV | 1074 mV | 0.21 | 7.0 x 5.6 | 81% | 71% |
| 30 nm | 4 meV | 274 mV | 0.09 | 7.1 x 5.7 | 80% | 71% |
| 12 nm | 4 meV | 53 mV | 0.04 | 7.0 x 7.1 | 79% | 68% |
| 52 nm (Princeton) | 8 meV | 3894 mV | 0.75 | 5.0 x 4.0 | 86% | 79% |
| 30 nm | 8 meV | 1018 mV | 0.34 | 5.0 x 4.1 | 86% | 79% |
| 12 nm | 8 meV | 216 mV | 0.18 | 4.2 x 5.0 | 86% | 79% |

At equal confinement every geometry gives the same yield: the valley-splitting yield is set by how hard the dot is
confined, not by the gate geometry as such. What geometry changes is the cost: a thin stack reaches the same dot with
about 20 times less gate voltage and a fifth of the oxide field, so under any real voltage or oxide-field limit it can
confine harder and keep more dots. (Oxide field here is plunger voltage over gate distance, a rough indicator only.)

*Whole double dots under lithography error* (`validation/double_dot_robust.py`). At equal drive (4 meV orbital), the
middle barrier is tuned for t = 30 µeV, then all gaps and all barrier widths are changed by -2, 0 and +2 nm at the same
voltages. Valley yield of the pair: both dots keep more than half of E_VS,flat, with both dots seeing the same random
staircase (0.2 deg, 300 layouts).

| | Princeton stack (52 nm, 50 nm gates) | thin stack (12 nm, 20 nm gates) |
|---|---|---|
| t across the nine lithography corners | 3.3 to 113 µeV (factor 34) | 10.7 to 76 µeV (factor 7) |
| corners with t inside 10-100 µeV | 3 of 9 | 9 of 9 |
| most sensitive dimension | gap: +-2 nm moves t by about 4x each way | gap: +-2 nm moves t by about 2.4x each way |
| pairs where both dots keep half of E_VS,flat | 61% | 68% |
| correlation of the two dots' step factors | 0.01 | -0.17 |

Tunnel coupling depends exponentially on the gaps between gates, so a 2 nm lithography error, normal for electron-beam
lithography, can push a Princeton-stack device out of its operating window; the thin stack keeps every corner inside a
factor-of-ten window. The two dots of a pair see almost independent step effects, so the pair yield is close to the
product of the single-dot yields.

Next: a wafer-level yield model, combining gate-dimension and threshold-voltage spreads with interface steps, checked
against published 300 mm wafer statistics (Neyens et al., Nature 629, 80 (2024)).

## Tests with exact answers

`tests/test_exact.py` checks each part against a result that is known exactly or computed independently:

| test | what it checks | result |
|---|---|---|
| `test_harmonic_levels` | 2D harmonic oscillator levels hw(n+1) with degeneracies 1, 2, 3, 4 | within 1% |
| `test_gate_far_and_near` | under a large gate the potential equals the gate voltage; far away it vanishes | pass |
| `test_analytic_vs_finite_difference` | closed-form gate potential against the 3D finite-difference solve | within 3 mV of 100 mV |
| `test_parallel_plate_capacitance` | capacitance solver against the exact parallel-plate result | exact to 1e-6 |
| `test_concentric_sphere_capacitance_converges` | sphere in a grounded shell; error must shrink as the grid is refined | 13% at h = a/3, 9% at h = a/6 |
| `test_tunnel_coupling_against_exact_double_well` | tunnel coupling of a double square well against the exact splitting from the transcendental equation, at two grid spacings | +2.7% at 0.25 nm; extrapolated within 0.1% |
| `test_valley_single_step_against_exact` | valley reduction factor for a straight monolayer step at four positions under a harmonic dot, against the exact Gaussian weights | within 2e-4 |
| `test_valley_staircase_against_exact` | regular staircases (miscut 0.2-2 deg, terraces 4-39 nm) against the exact sum over terraces | within 2.3e-3 |
| `test_yield_estimator_against_exact` | Monte Carlo valley-splitting yield over random staircase positions against the exact yield from the closed-form terrace sum | within 3 standard errors |
| `test_layout_defaults_reproduce_princeton` | the generalised gate layout with default arguments gives the Princeton gate positions and potential | to 1e-12 |
| `test_two_electron_ci_against_exact_relative_motion` | singlet, triplet and exchange of two electrons in a harmonic trap against the separated centre-of-mass + relative-motion solution | within 0.02 meV |

Run them with `python -m pytest tests` (numpy and scipy are the only dependencies).

## Model and its limits

- Vertical motion is frozen in the lowest subband; its extent enters only through a softened Coulomb kernel.
- Valley splitting: only the step reduction factor and the gate field are computed; the flat-interface coupling
  strength is an input, and alloy disorder (relevant for Si/SiGe) is not included. Spin-orbit coupling is not included.
- The closed-form electrostatics assumes a uniform dielectric and a "frozen" surface between gates; the
  finite-difference solver includes the oxide/silicon contrast.
- No disorder, interface charge or charge noise yet.

## Units

Lengths in nm, energies in meV, voltages in mV (`qubitfoundry/units.py`).

## License

MIT
