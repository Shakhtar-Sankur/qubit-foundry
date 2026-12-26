"""Valley splitting of an electron at a silicon (100) interface, and how atomic steps reduce it.

At a (100) interface the two out-of-plane conduction valleys (at +-k0 along z) are coupled by the sharp
interface. For a flat interface the coupling Delta_flat grows with the vertical electric field F that presses
the electron against it, and the valley splitting is E_VS = 2 |Delta|.

An atomic step moves the interface by one monolayer (a/4 = 0.136 nm). The intervalley coupling carries the
phase exp(-2 i k0 z_interface), so each monolayer step shifts the local coupling phase by

    theta = 2 k0 a / 4  (= 0.84 pi for k0 = 0.84 x 2 pi / a).

For a dot whose in-plane probability density is |psi(x, y)|^2 over an interface whose height in monolayers is
n(x, y), the coupling is averaged over the dot:

    Delta = Delta_flat(F) * R,   R = sum |psi|^2 exp(-i theta n) dA,   0 <= |R| <= 1.

|R| = 1 for a flat interface; a step through the middle of a dot gives |R| = |cos(theta / 2)| = 0.25.
This is the standard interface-step picture (Friesen et al., Phys. Rev. B 75, 115318 (2007); Gamble et al.,
Appl. Phys. Lett. 109, 253101 (2016)).

What this module computes without fitted parameters: the step reduction factor R for a real dot wavefunction
and a given step geometry, and the vertical gate field at the interface. The flat-interface coupling per unit
field is not computed here; it enters as an explicit slope (meV per MV/m) chosen by the user.
"""
import numpy as np

from .electrostatics import gate_potential

A_SI = 0.5431                       # silicon lattice constant (nm)
K0 = 0.84 * 2 * np.pi / A_SI        # valley minimum along z (Gamble et al. 2016)
STEP = A_SI / 4                     # monolayer step height (nm)
THETA = 2 * K0 * STEP               # valley phase per monolayer step (rad), 0.84 pi


def step_factor(grid, psi, height, theta=THETA, oversample=8):
    """Complex reduction factor R = integral |psi|^2 exp(-i theta n) dA.

    height is either an integer array of the interface height in monolayers on the grid, or a function
    height(X, Y) returning it anywhere. With a function, every grid cell is sampled at oversample x oversample
    points, so steps that fall inside a cell are placed to a fraction of the grid spacing (the density is taken
    as constant over each cell). psi is normalised so that sum |psi|^2 dA = 1."""
    rho = np.abs(psi) ** 2
    if not callable(height):
        return complex(np.sum(rho * np.exp(-1j * theta * height)) * grid.dA)
    k = oversample
    off = (np.arange(k) + 0.5) / k - 0.5
    ph = np.zeros(grid.shape, complex)
    for ox in off:
        for oy in off:
            ph += np.exp(-1j * theta * height(grid.X + ox * grid.dx, grid.Y + oy * grid.dy))
    return complex(np.sum(rho * ph / k**2) * grid.dA)


def staircase(miscut_deg, direction_deg=0.0, offset=0.0):
    """Regular steps from a miscut substrate: terraces of width L = STEP / tan(miscut) perpendicular to
    direction_deg; offset (nm) moves the staircase. Returns height(X, Y) in monolayers."""
    if miscut_deg == 0:
        return lambda X, Y: np.zeros(np.shape(X), int)
    L = STEP / np.tan(np.radians(miscut_deg))
    c, s = np.cos(np.radians(direction_deg)), np.sin(np.radians(direction_deg))
    return lambda X, Y: np.floor((X * c + Y * s - offset) / L).astype(int)


def random_terraces(extent, mean_terrace, rng, direction_deg=0.0, meander=0.0, meander_len=20.0):
    """Steps at random positions (terrace widths drawn from an exponential distribution with the given mean,
    in nm), running perpendicular to direction_deg, covering |coordinate| <= extent (nm). meander (nm) gives the
    step edges a smooth random wiggle (the same for every edge, rms meander, wavelengths of order meander_len
    nm). Returns height(X, Y) in monolayers."""
    c, s = np.cos(np.radians(direction_deg)), np.sin(np.radians(direction_deg))
    edges = [-extent - meander * 4 + rng.uniform(0, mean_terrace)]
    while edges[-1] < extent + meander * 4:
        edges.append(edges[-1] + rng.exponential(mean_terrace))
    edges = np.array(edges)
    kk = np.arange(1, 9)                              # Fourier modes, wavelengths 8*meander_len / k
    amp = rng.normal(size=kk.size) / kk
    ph = rng.uniform(0, 2 * np.pi, kk.size)
    norm = np.sqrt(0.5 * np.sum(amp ** 2))

    def height(X, Y):
        u = X * c + Y * s                             # across the steps
        if meander > 0:
            v = -X * s + Y * c                        # along the steps
            w = sum(a * np.sin(2 * np.pi * q * v / (meander_len * 8) + p) for a, q, p in zip(amp, kk, ph))
            u = u + meander * w / norm
        return np.searchsorted(edges, u).astype(int)
    return height


def interface_field(X, Y, depth, gates, voltages=None, h=0.05):
    """Vertical electric field (MV/m, pointing into the silicon pulls electrons to the interface when positive)
    at the interface plane, from the closed-form gate potentials by a central difference in depth.
    1 mV/nm = 1 MV/m. Uniform dielectric, as for gate_potential."""
    up = gate_potential(X, Y, depth - h, gates, voltages)
    dn = gate_potential(X, Y, depth + h, gates, voltages)
    return (up - dn) / (2 * h)


def dot_field(grid, psi, F):
    """Field averaged over the dot's probability density."""
    return float(np.sum(np.abs(psi) ** 2 * F) * grid.dA)


def valley_splitting(F, R, slope):
    """E_VS (meV) = slope (meV per MV/m) * F (MV/m) * |R|."""
    return slope * F * abs(R)
