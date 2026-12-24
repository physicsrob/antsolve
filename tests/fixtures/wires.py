"""Reference geometries for comparing a design with an independent wire plan."""

from math import sqrt

from antsolve import Model, Wire, parse_program
from antsolve.kernels import Plan

from . import model


def doublet(arm, line, *, spacing=0.1, offset=0.0):
    """Two 10 m arms and a 14 m parallel pair. The only bridge is the drive."""
    h = spacing / 2
    z = 15 - sqrt(14**2 - offset**2)
    left, right = (0, -h, 15), (0, h, 15)
    a, b = (offset, -h, z), (offset, h, z)
    wires = (
        Wire(1, arm, left, (-10, -h, 15), 0.001),
        Wire(2, arm, right, (10, h, 15), 0.001),
        Wire(3, line, a, left, 0.001),
        Wire(4, line, b, right, 0.001),
        Wire(5, 1, a, b, 0.001),
    )
    return Model(wires, sources=((5, 1, 1 + 0j),), f=7.1)


def cases():
    models = {"doublet": doublet(10, 14)}
    for name in ("half", "bend", "parallel_lines", "yagi"):
        (job,) = parse_program(model(name).read_bytes()).executions
        models[name] = job.model
    return models


def routed(x, k, mhz):
    """Guide at (x, ±0.05, 11) m. At x = 3 each feeder runs 9 + 5 m."""
    wires = []
    for y, tip in ((-0.05, -10), (0.05, 10)):
        shack, guide, joint = (3, y, 2), (x, y, 11), (0, y, 15)
        wires.extend(
            (
                Wire(1, 9 * k, shack, guide, 0.001),
                Wire(2, 5 * k, guide, joint, 0.001),
                Wire(3, 10 * k, joint, (tip, y, 15), 0.001),
            )
        )
    wires.append(Wire(4, 1, (3, -0.05, 2), (3, 0.05, 2), 0.001))
    return Plan(Model(tuple(wires), ((4, 1, 1 + 0j),), mhz, ground=0, ge=0, soil=(13, 0.005)))


def resistance(x, k, mhz):
    """Independently reconstruct each perturbed design at the same counts."""
    plan = routed(x, k, mhz)
    a, _, c = plan.solve()[-1]
    return (1 / (a + c)[plan.feeds[0]]).real


def midpoint_sum(offset):
    """A separate free-space control. Both wires point toward the antenna."""
    plan = Plan(doublet(10, 15, offset=offset))
    a, _, c = plan.solve()[-1]

    def midpoint(tag):
        (indices,) = (plan.tags == tag).nonzero()
        if len(indices) % 2 != 1:
            raise ValueError("expected a center at half the physical line length")
        return (a + c)[indices[len(indices) // 2]]

    return midpoint(3) + midpoint(4)


GROUND_WIRE = """CE Short horizontal dipole over finite ground
GW 1 11 -10 0 4 10 0 4 .001
GE 1
GN 2 0 0 0 13 .005
FR 0 1 0 0 7.15
EX 0 1 6 0 1
XQ
"""
