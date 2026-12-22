"""A two-wire-fed dipole with Iizuka and King's case II dimensions."""

from dataclasses import dataclass, replace
from math import pi

import numpy as np
from antsolve import DefaultSolver
from antsolve.solvers.joint import Port, TubePath, ring_current

FREQUENCY = 833.33e6
WAVELENGTH = 0.360
RADIUS = 0.00318
SPACING = 0.01270
BRIDGE_RADIUS = 0.00460
YC_MS = 6.33
STATIONS = (1.0, 1.5, 2.0, 2.5, 3.0)


@dataclass(frozen=True)
class Model:
    depth: float = 0.450
    turn: float = 1.5 * RADIUS
    center_only: bool = False
    conductivity: float | None = None
    mesh: int = 1
    angular: int = 3
    order: int = 10


NOMINAL = Model()
TRIALS = {
    "nominal": NOMINAL,
    "axial": replace(NOMINAL, mesh=0),
    "angular": replace(NOMINAL, angular=2),
    "quadrature": replace(NOMINAL, order=8),
    "longer": replace(NOMINAL, depth=0.540),
    "launch": replace(NOMINAL, center_only=True),
    "tight": replace(NOMINAL, turn=1.1 * RADIUS),
    "wide": replace(NOMINAL, turn=2.5 * RADIUS),
    "metal": replace(NOMINAL, conductivity=15e6),
}


def port(phase, model):
    """Hold the two tips, upper tangents and line spacing fixed as the turns change."""
    h = phase * WAVELENGTH / (2 * pi)
    r = model.turn
    rb = BRIDGE_RADIUS
    arm = h - SPACING / 2 - r
    end = 0.025
    mid = model.depth - rb - r - 2 * end
    n = model.mesh
    feeder = round((16 + 6 * n) * mid / 0.39)
    path = TubePath((-h, 0, 0), (1, 0, 0), first=(0, 1, 0))

    def leg():
        path.line(end, 3 + n, grading=1.8)
        path.line(mid, feeder)
        path.line(end, 3 + n, grading=-1.8)

    path.line(arm / 2, 4 + n, grading=1.8)
    path.line(arm / 2, 3 + n, grading=-1.5)
    path.arc(r, (0, 0, -1), 3 + n)
    leg()
    path.arc(rb, (1, 0, 0), 3 + n)
    path.line(SPACING - 2 * rb, 4, drive=True)
    path.arc(rb, (0, 0, 1), 3 + n)
    leg()
    path.arc(r, (1, 0, 0), 3 + n)
    path.line(arm / 2, 3 + n, grading=1.5)
    path.line(arm / 2, 4 + n, grading=-1.8)
    drive = path.port(radius=RADIUS, m=model.angular)
    if model.center_only:
        gradient = np.zeros_like(drive.drive)
        center = np.flatnonzero(drive.drive)[1:-1]
        gradient[center] = 1 / drive.surface.length[center].sum()
        drive = Port(drive.surface, gradient)
    return drive


def current(body, distances, right):
    """Read straight sections, positive along the path on both legs."""
    t = body.surface
    side = 1 if right else -1
    indices = np.flatnonzero((t.tangent[:, 2] == side) & ~t.curvature.any(axis=1))
    # Panels follow path direction. Sort both distances along the path.
    starts = t.origin[indices, 2] * side
    target = -distances * side
    panel = np.searchsorted(starts, target, side="right") - 1
    if np.any(panel < 0):
        raise ValueError("measurement before a straight leg")
    f = (target - starts[panel]) / t.length[indices[panel]]
    return ring_current(body, indices[panel], f).numpy()


def waves(k, s, current):
    """Two current waves referred to s=0. Voltage reflection is minus B/A."""
    phase = np.exp(1j * k * s)
    matrix = np.column_stack((phase, phase.conj()))
    (a, b), _, rank, _ = np.linalg.lstsq(matrix, current, rcond=None)
    if rank != 2 or not abs(a) > 0:
        raise ValueError("unresolved incident and reflected waves")
    error = np.linalg.norm(current - matrix @ [a, b]) / np.linalg.norm(current)
    return a, b, error


def solve(phase, model):
    feed = port(phase, model)
    sigma = None if model.conductivity is None else (model.conductivity,)
    state = (
        DefaultSolver()
        .prepare_surfaces(feed, frequency_hz=FREQUENCY, order=model.order, conductivity=sigma)
        .solve()
    )
    body = state.currents[0]
    s = np.linspace(0.090, 0.360, 61)
    left, right = [current(body, s, v) for v in (False, True)]
    j = 0.5 * (left + right)
    k = float(state.k)
    a, b, error = waves(k, s, j)
    gamma = -b / a
    y = YC_MS * (1 - gamma) / (1 + gamma)
    windows = {}
    for label, sub in (("near", slice(0, 41)), ("far", slice(20, 61))):
        ai, bi, _ = waves(k, s[sub], j[sub])
        windows[label] = -bi / ai
    phases = {
        label: gamma * np.exp(-2j * k * ds) for label, ds in (("up", -RADIUS), ("down", RADIUS))
    }
    z = state.impedance.item()
    values = {"gamma": gamma, "A": a, "B": b, "Zdrive": z, **windows, **phases}
    return dict(
        panels=feed.surface.panels,
        k=k,
        G_mS=y.real,
        B_mS=y.imag,
        **{
            key + suffix: val
            for key, v in values.items()
            for suffix, val in (("_re", v.real), ("_im", v.imag))
        },
        fit_error=error,
        common_ratio=np.linalg.norm(left - right) / np.linalg.norm(left + right),
        accepted_W=state.accepted_power.item(),
        radiated_W=state.radiated_power(order=20).item(),
        heat_W=state.conductor_losses.sum().item(),
        residual=state.relative_residual,
    )
