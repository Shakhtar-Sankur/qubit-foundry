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


def centres(w_plunger=W, w_barrier=W, gap=GAP):
    """Gate centres along the channel: barrier, plunger, barrier, plunger, barrier, with PL at x = 0."""
    step = w_plunger / 2 + gap + w_barrier / 2
    return dict(TL=-step, PL=0.0, TM=step, PR=2 * step, TR=3 * step)


def princeton(V, chan=CHAN, w_plunger=W, w_barrier=W, gap=GAP, d_al=D_AL, d_poly=D_POLY):
    """(aluminium gates, poly gates, d_al, d_poly) for voltages V (mV) with keys TL, PL, TM, PR, TR, poly.
    The defaults are the Princeton device; the keyword arguments give the design variants studied by the yield
    designer (plunger and barrier widths, gaps, gate-to-interface distances, channel width)."""
    c = centres(w_plunger, w_barrier, gap)
    width = dict(TL=w_barrier, PL=w_plunger, TM=w_barrier, PR=w_plunger, TR=w_barrier)
    al = [Gate(n, c[n] - width[n] / 2, c[n] + width[n] / 2, -chan / 2, chan / 2, V[n]) for n in c]
    poly = [Gate('polyN', -2000, 2000, chan / 2, 2000, V['poly']), Gate('polyS', -2000, 2000, -2000, -chan / 2, V['poly'])]
    return al, poly, d_al, d_poly


def potential(grid, V, chan=CHAN, **geom):
    """Electron potential energy (meV) at the interface: -e * phi, 1 mV -> 1 meV."""
    al, poly, d_al, d_poly = princeton(V, chan, **geom)
    return -(gate_potential(grid.X, grid.Y, d_al, al) + gate_potential(grid.X, grid.Y, d_poly, poly))


def field(grid, V, chan=CHAN, **geom):
    """Vertical gate field (MV/m) at the interface."""
    al, poly, d_al, d_poly = princeton(V, chan, **geom)
    return interface_field(grid.X, grid.Y, d_al, al) + interface_field(grid.X, grid.Y, d_poly, poly)


# The paper gives the layout but not the operating voltages. The demonstrations use nominal voltages typical of
# silicon MOS devices: TL = TR = 500 mV, PL = 1000 mV, PR = 980 mV (slightly detuned), TM = 650 mV, screening gates 0.
# They are guesses, not measured operating points; the model has no electron layer or interface charge, so absolute
# dot sizes and vertical fields are uncertain, and design comparisons are made at the same voltages.


def nominal(**override):
    V = dict(TL=500.0, PL=1000.0, TM=650.0, PR=980.0, TR=500.0, poly=0.0)
    V.update(override)
    return V


def device_grid(h=0.5, margin=60.0, w_plunger=W, w_barrier=W, gap=GAP, half_width=60.0):
    """Grid covering all five gates plus a margin, so no dot is held by the grid edge."""
    from .quantum import Grid2D
    c = centres(w_plunger, w_barrier, gap)
    x = np.arange(c['TL'] - w_barrier / 2 - margin, c['TR'] + w_barrier / 2 + margin + 1e-9, h)
    y = np.arange(-half_width, half_width + 1e-9, h)
    return Grid2D(x, y)


def left_dot(grid, U, w_plunger=W, w_barrier=W, gap=GAP, n_states=10, min_weight=0.9):
    """Ground state and first excited orbital of the dot under the left plunger: the two lowest states with at least
    min_weight of their probability left of the middle barrier's centre. Returns (E0, E1, psi0, weights)."""
    from .quantum import single_particle
    c = centres(w_plunger, w_barrier, gap)
    E, psi = single_particle(grid, U, n_states=n_states)
    left = grid.X < c['TM']
    w = np.array([np.sum(np.abs(p[left]) ** 2) * grid.dA for p in psi])
    idx = [k for k in range(len(E)) if w[k] >= min_weight]
    if len(idx) < 2:
        raise ValueError('fewer than two states localised in the left dot')
    return float(E[idx[0]]), float(E[idx[1]]), psi[idx[0]], w


def dot_states(grid, U, side='left', w_plunger=W, w_barrier=W, gap=GAP, n_states=12, min_weight=0.9):
    """Ground state and first excited orbital of the dot under the left or right plunger: the two lowest states with
    at least min_weight of their probability on that side of the middle barrier's centre. Returns (E0, E1, psi0)."""
    from .quantum import single_particle
    c = centres(w_plunger, w_barrier, gap)
    E, psi = single_particle(grid, U, n_states=n_states)
    mask = grid.X < c['TM'] if side == 'left' else grid.X > c['TM']
    w = np.array([np.sum(np.abs(p[mask]) ** 2) * grid.dA for p in psi])
    idx = [k for k in range(len(E)) if w[k] >= min_weight]
    if len(idx) < 2:
        raise ValueError(f'fewer than two states localised in the {side} dot')
    return float(E[idx[0]]), float(E[idx[1]]), psi[idx[0]]
