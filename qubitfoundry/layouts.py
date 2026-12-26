"""Gate layouts used in the design demonstrations.

Princeton silicon MOS double dot (arXiv:1810.06516): aluminium gates TL, PL, TM, PR, TR (50 nm wide, 10 nm gaps, 52 nm
above the interface through oxide and ALD Al2O3) cross a channel defined by two poly-Si screening gates (30 nm above
the interface). Where a screening gate lies under an aluminium gate it screens it, so an aluminium gate acts on the
silicon only through the channel opening: each aluminium gate is modelled by its footprint inside the channel,
|y| < chan / 2. The closed-form potentials (Davies et al. 1995) assume a uniform dielectric; fringing through the
edges of the screening gates is approximated by the footprint edges.
"""
import numpy as np

from .electrostatics import Gate, gate_potential
from .valley import interface_field

D_POLY, D_AL = 30.0, 52.0
W, GAP, CHAN = 50.0, 10.0, 80.0
P = W + GAP
CENTRES = dict(TL=-P, PL=0.0, TM=P, PR=2 * P, TR=3 * P)


def princeton(V, chan=CHAN):
    """(aluminium gates, poly gates) for voltages V (mV) with keys TL, PL, TM, PR, TR, poly."""
    al = [Gate(n, c - W / 2, c + W / 2, -chan / 2, chan / 2, V[n]) for n, c in CENTRES.items()]
    poly = [Gate('polyN', -2000, 2000, chan / 2, 2000, V['poly']), Gate('polyS', -2000, 2000, -2000, -chan / 2, V['poly'])]
    return al, poly


def potential(grid, V, chan=CHAN):
    """Electron potential energy (meV) at the interface: -e * phi, 1 mV -> 1 meV."""
    al, poly = princeton(V, chan)
    return -(gate_potential(grid.X, grid.Y, D_AL, al) + gate_potential(grid.X, grid.Y, D_POLY, poly))


def field(grid, V, chan=CHAN):
    """Vertical gate field (MV/m) at the interface."""
    al, poly = princeton(V, chan)
    return interface_field(grid.X, grid.Y, D_AL, al) + interface_field(grid.X, grid.Y, D_POLY, poly)


# The paper gives the layout but not the operating voltages. The demonstrations use the voltage pattern
# TL = TR = 500, PL = 1000, PR = 980, TM = 650 (arbitrary units) scaled by one factor chosen so that the left dot's
# first excited orbital is 1.2 meV, the value Kim et al. measured. Voltages below are in model mV after scaling.
# The model has no electron layer or interface charge, so absolute vertical fields from it are not meaningful.
VOLTAGE_SCALE = 0.1415


def calibrated(**override):
    s = VOLTAGE_SCALE
    V = dict(TL=500 * s, PL=1000 * s, TM=650 * s, PR=980 * s, TR=500 * s, poly=0.0)
    V.update(override)
    return V
