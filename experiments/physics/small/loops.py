"""Coaxial two-port benchmark and resonantly loaded single loop."""

from math import pi

import numpy as np
import torch

from antsolve.kernels import NEC2
from antsolve.solvers import loading
from antsolve.solvers.kernels import Integrated
from antsolve.solvers.problem import Sampling, Series, Wires

from .split import Split, radiation
from .square import real


def circles(n, cuts, wire, hz, radius, gap=None, port_cuts=1):
    """Inscribed polygons with a fixed 10 mm port in each first chord."""
    a = (torch.arange(n, dtype=torch.float64) - 0.5) * (2 * pi / n)
    x, y = radius * a.cos(), radius * a.sin()
    x = torch.cat((x[:1], x[:1], x[:1], x[1:]))
    y = torch.cat((y[:1], real([-0.005, 0.005]), y[1:]))
    points, legs, parts = [], [], []
    levels = [0.0] if gap is None else [0.0, gap]
    for z in levels:
        first = len(points)
        points.extend(torch.stack((x, y, torch.zeros_like(y) + z), 1))
        legs.extend((first + i, first + (i + 1) % len(x)) for i in range(len(x)))
        parts.extend((cuts, port_cuts, cuts) + (cuts,) * (n - 1))
    wires = Wires(tuple(points), tuple(legs), (real(wire),) * len(legs))
    mesh = Sampling((1,) * len(legs), tuple(parts))
    op = Integrated(wires, mesh, hz, retain=True)
    assert op.plan.n == sum(parts)
    m = op.plan.n // len(levels)
    cycles = (op.plan.idx[:, None] // m == torch.arange(len(levels))).double()
    split = Split(op, cycles, [j * m + m - 1 for j in range(len(levels))])
    v = torch.zeros_like(cycles, dtype=torch.complex128)
    for j in range(len(levels)):
        v[j * m + cuts : j * m + cuts + port_cuts, j] = 1 / port_cuts
    return split, v


def maxwell(gap=1.0):
    """One angular integral of the Neumann formula and its derivative, R = 1 m."""
    t, w = np.polynomial.legendre.leggauss(96)
    c = np.cos(pi * (1 + t))
    r = np.sqrt(gap**2 + 2 - 2 * c)
    factor = 1e-7 * 2 * pi**2
    return factor * (w @ (c / r)), -factor * gap * (w @ (c / r**3))


def two_port(n, cuts, wire, hz, gap):
    split, drive = circles(n, cuts, wire, hz, 1.0, gap)
    y = drive.mT @ split.mean @ split.solve(drive)
    z = torch.linalg.inv(y)
    return z.imag / (2 * pi * hz)


def mutual(n, cuts, wire, hz, *, ad=True):
    args = (n, cuts, wire, hz)
    gap = real(1.0).requires_grad_(ad)
    matrix = two_port(*args, gap)
    m = matrix[0, 1]
    slope = float(torch.autograd.grad(m, gap)[0]) if ad else None
    values = []
    for h in (1e-3, 5e-4):
        values.append(float((two_port(*args, 1 + h) - two_port(*args, 1 - h))[0, 1] / (2 * h)))
    fd = (4 * values[1] - values[0]) / 3
    ref, change = maxwell()
    return dict(
        sides=n,
        cuts=cuts,
        wire_m=wire,
        hz=hz,
        M_H=float(m.detach()),
        slope_H_m=fd,
        M_rel=float(m.detach()) / ref - 1,
        slope_rel=fd / change - 1,
        fd_rel=values[1] / fd - 1,
        ad_rel=slope / fd - 1 if ad else None,
        reciprocity=float((matrix[1, 0] / m - 1).detach()),
    )


F0, R0, LOSS = 600000.0, 0.5, 0.10


def loaded(freq, radius, cap=None, *, power=False):
    split, cols = circles(16, 1, 0.001, freq, radius, port_cuts=2)
    op = split.op
    v = cols[:, 0]
    port = v @ split.mean
    bare = 1 / (port @ split.solve(v))
    if cap is None:
        return float(op.geometry.wavelength / (NEC2.load_scale * bare.imag))
    series = Series(1, LOSS, 0, cap)
    load = loading.prepare((series,), op.cells, op.geometry, integrated=True)
    x = split.solve(v, load)
    z = 1 / (port @ x)
    if not power:
        return z
    with torch.no_grad():
        cycle, tree = split.components(x)
        prad = radiation(op.geometry, cycle, tree)
        pin = (port @ x).real / 2
        pload = load.loss_w(
            split.mean @ x, (tree[:, 0] + cycle - tree[:, 2], tree[:, 1], tree[:, 2])
        )
        law = LOSS - 1j * op.geometry.wavelength / (NEC2.load_scale * cap)
        stats = dict(
            R_ohm=float(z.real),
            X_ohm=float(z.imag),
            law_ohm=float(abs(z - bare - law)),
            input_W=float(pin),
            radiation_W=float(prad),
            load_W=float(pload),
            balance=float((pload + prad) / pin - 1),
            radiation_rel=float(2 * prad * z.abs().square() / bare.real - 1),
        )
    return z, stats


def tune(ratio, cap):
    freq = real(F0 * ratio).requires_grad_()
    radius = real(R0).requires_grad_()
    z, stats = loaded(freq, radius, cap, power=True)
    ds = torch.autograd.grad(z.real, (freq, radius), retain_graph=True)
    dt = torch.autograd.grad(z.imag, (freq, radius))
    for i, (name, x0) in enumerate((("f", F0 * ratio), ("r", R0))):
        slope = complex(ds[i], dt[i])

        def sample(step):
            if i:
                return complex(loaded(F0 * ratio, x0 + step, cap))
            return complex(loaded(x0 + step, R0, cap))

        fd = []
        for step in (2e-3 * x0, 1e-3 * x0):
            fd.append((sample(step) - sample(-step)) / (2 * step))
        ref = (4 * fd[1] - fd[0]) / 3
        stats[name + "_real"] = slope.real
        stats[name + "_imag"] = slope.imag
        stats[name + "_ad_rel"] = max(
            abs(slope.real / ref.real - 1), abs(slope.imag / ref.imag - 1)
        )
        stats[name + "_fd_rel"] = max(
            abs(fd[1].real / ref.real - 1), abs(fd[1].imag / ref.imag - 1)
        )
    return dict(hz=F0 * ratio, cap_F=cap, **stats)
