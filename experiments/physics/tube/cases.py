"""Drive and cuts common to the independent and shipped solvers."""

from dataclasses import replace

import torch

from compatibility.validation.protocol import TAPERS
from antsolve import DefaultSolver
from antsolve.solvers.problem import Sampling, Voltage, Wires

from .surface import Dipole


def single(at=14, left_mm=2.0, offset_mm=0.0):
    half = 0.25 / 21
    ends = [-0.25, -half, half]
    counts = [10, 1]
    if at > 11:
        ends.append(half * (2 * at - 21) + 0.001 * offset_mm)
        counts.append(at - 11)
    radii = [0.001 * left_mm] * len(counts) + [0.001]
    return Dipole((*ends, 0.25), tuple(radii), (*counts, 21 - at), 1, 300.0)


def taper(name):
    pieces = TAPERS[name]
    _, diameter, n = pieces[0]
    positive = [e * 0.0254 for e, _, _ in pieces]
    half = positive[0] / n
    arms = [(0.0127 * d, count) for _, d, count in pieces[1:]]
    if n > 1:
        arms.insert(0, (0.0127 * diameter, (n - 1) // 2))
        positive.insert(0, half)
    radii, counts = zip(*arms[::-1], (0.0127 * diameter, 1), *arms)
    return Dipole((*(-z for z in positive[::-1]), *positive), radii, counts, len(arms), 14.175)


def default(shape, scale, mhz, graded=False):
    def scalar(x):
        return torch.as_tensor(x, dtype=torch.float64)

    origin = scalar(0)
    points = tuple(torch.stack((origin, origin, scalar(z))) for z in shape.ends)
    wires = Wires(
        points, tuple((i, i + 1) for i in range(len(points) - 1)), tuple(map(scalar, shape.radii))
    )
    sampling = Sampling.from_counts(shape.counts, scale)
    if graded:
        joints = tuple(
            i + 1 for i, (a, b) in enumerate(zip(shape.radii, shape.radii[1:])) if a != b
        )
        sampling = replace(sampling, corner_joints=joints)
    system = DefaultSolver().prepare(wires, sampling, mhz * 1e6)
    response = system.excite((Voltage(shape.feed, 1),))
    return 1 / response.port_currents_a[0], response
