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
| Lever arms, tunnel coupling, double-dot workflow | in progress |
| Validation against a published few-electron silicon device | in progress |
| GPU path for large 3D grids | planned |

Nothing here is a claim about real devices until the validation row is done.

## Tests with exact answers

`tests/test_exact.py` checks each part against a result that is known exactly or computed independently:

| test | what it checks | result |
|---|---|---|
| `test_harmonic_levels` | 2D harmonic oscillator levels hw(n+1) with degeneracies 1, 2, 3, 4 | within 1% |
| `test_gate_far_and_near` | under a large gate the potential equals the gate voltage; far away it vanishes | pass |
| `test_analytic_vs_finite_difference` | closed-form gate potential against the 3D finite-difference solve | within 3 mV of 100 mV |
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
