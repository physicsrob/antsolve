"""Coupling to an undriven square beside a voltage-driven dipole."""

from functools import lru_cache
from math import pi

import numpy as np
import torch

from antsolve.kernels import NEC2
from antsolve.solvers.integrals import assembly, cylinder
from antsolve.solvers.kernels import Integrated
from antsolve.solvers.problem import Sampling, Voltage, Wires

from .split import Split, midpoint, radiation, weights

C = NEC2.speed_mhz * 1e6


def real(x):
    return torch.as_tensor(x, dtype=torch.float64)


def square(side, cuts, arm, hz):
    points = (
        (-side / 2, 0.2 * side, 0),
        (side / 2, 0.2 * side, 0),
        (side / 2, 1.2 * side, 0),
        (-side / 2, 1.2 * side, 0),
        (-0.5, 0, 0),
        (-0.005, 0, 0),
        (0.005, 0, 0),
        (0.5, 0, 0),
    )
    edges = ((0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7))
    radii = (side / 1000,) * 4 + (0.001,) * 3
    wires = Wires(tuple(map(real, points)), edges, tuple(map(real, radii)))
    parts = cuts if isinstance(cuts, tuple) else (cuts,) * 4
    mesh = Sampling((1,) * 7, parts + (arm, 1, arm))
    return Integrated(wires, mesh, hz, retain=True)


def local_residual(op, n, rows, current):
    """Repeat the local reactions and sum constant tests before projection.

    Radii are constant on each connected component. The radius-step
    correction is therefore zero, and both directional kernels are averaged.
    Accumulate the diagnostic in extended precision where available.
    """
    h, _ = assembly.fields(op.plan, op.geometry)
    h = cylinder.correct(h, op.geometry)
    constant = ((h[::3] + h.mT[::3]) / 2)[:n]
    delta = constant.numpy().sum(0, dtype=np.clongdouble) - rows.numpy()
    source = current.flatten().numpy()
    return complex(delta[3 * n :] @ source[3 * n :]), complex(delta @ source)


def probe(side, cuts, arm, hz):
    op = square(side, cuts, arm, hz)
    n = sum(op.cells.parts[:4])
    q = (op.plan.idx < n).to(torch.complex128)[:, None]
    split = Split(op, q, [0])
    drive = op.plan.voltage.new_zeros(op.plan.n)
    drive[sum(op.cells.parts[:5])] = 1
    ordinary = op.excite((Voltage(5, 1),))
    old = op.factors.solve(op.mean.mT @ drive)
    x = split.solve(drive)
    cycle, tree = split.components(x)
    u = weights(op.geometry, op.trial, q)[:, 0]
    vector = split.rows[0] @ op.trial.flatten(0, 1)
    total = u @ op.matrix
    induced = vector[n:] @ old[n:]
    residual = (total[n:] - vector[n:]) @ old[n:]
    full = (total - vector) @ old
    local_dip, local_full = local_residual(op, n, split.rows[0], op.trial @ old)
    old_pin = ordinary.port_currents_a[0].real / 2
    old_rad = radiation(op.geometry, 0 * cycle, op.trial @ old)
    pin = (split.mean @ x).real @ drive.real / 2
    prad = radiation(op.geometry, cycle, tree)
    return dict(
        side=side,
        cuts=cuts,
        arm=arm,
        hz=hz,
        n=op.plan.n,
        old=complex(ordinary.segment_currents_a[0] / hz),
        old_stable=complex(midpoint(op, 0 * cycle, op.trial @ old) / hz),
        new=complex(midpoint(op, cycle, tree) / hz),
        local_dip=local_dip,
        local_full=local_full,
        volts=complex(induced),
        dip=complex(residual),
        full=complex(full),
        L_rel=float(split.z[0, 0].imag / (2 * pi * hz * static_L(side)) - 1),
        old_power=float(old_rad / old_pin - 1),
        pin=float(pin),
        power=float(prad / pin - 1),
        old_cond=float(torch.linalg.cond(op.matrix)),
        new_cond=float(torch.linalg.cond(split.matrix())),
    )


@lru_cache(maxsize=2)
def static_L(side):
    """One-dimensional self-inductance of this square in the static kernel."""
    from scipy.special import betaincc, ellipkm1

    a = side / 1000

    def line(d):
        return 2 * (side * np.arcsinh(side / d) - np.hypot(side, d) + d)

    # Perpendicular sides make no contribution. The opposite parallel
    # side carries the reversed current. Only self pairs see the taper.
    result = 4 * (line(a) - line(np.hypot(side, a)))
    x, w = np.polynomial.legendre.leggauss(64)
    t, w = (1 + x) / 2, w / 2
    for z, dz in ((t**6, 6 * t**5), (1 + 15 * t, 15), (16 + 32 * t, 32)):
        # Ring mean in units of wire radius. Integrate the same smooth
        # cutoff by its beta density 2772 y^5 (1-y)^5, y=(z-16)/32.
        step = np.clip((z - 16) / 32, 0, 1)
        window = betaincc(6, 6, step)
        ring = 2 * ellipkm1(z**2 / (z**2 + 4)) / (pi * np.hypot(z, 2))
        radial = ring - 1 / np.hypot(z, 1)
        result += 8 * (w @ (dz * (side - a * z) * radial * window))
    return NEC2.eta * NEC2.two_pi / (8 * pi**2 * C) * result
