"""Reduce the W4RNL reciprocity failure to one change of radius."""

from itertools import product

from necneo import Model, Wire
from necneo.kernels import Plan
from necneo.solvers import sinusoidal
from necneo.solvers.integrals import assembly

from .controls import write
from .taper import evaluate


def measure(step, left_mm, ek, parts):
    point = (-0.25 + step * 0.5 / 21, 0, 0)
    wires = (
        Wire(1, parts * step, (-0.25, 0, 0), point, left_mm * 1e-3),
        Wire(2, parts * (21 - step), point, (0.25, 0, 0), 0.001),
    )
    sources = tuple((0, 10 * parts + i + 1, 1 / parts) for i in range(parts))
    plan = Plan(Model(wires, sources, 300, ek=ek), kh=None)
    g = plan.geometry()
    trial = sinusoidal._trial(plan, g)
    tested, _ = assembly.wire_map(plan, g, trial)
    voltages = plan.voltage.new_zeros(plan.n, 2)
    voltages[:, 0] = plan.voltage
    voltages[15 * parts : 16 * parts, 1] = 1 / parts
    return dict(
        step=step,
        left_mm=left_mm,
        kernel="ek" if ek else "thin",
        segments=plan.n,
        **evaluate(plan, g, trial, tested @ trial.flatten(0, 1), voltages),
    )


def rows():
    for args in product((19, 14, 11), (1, 1.25, 2), (False, True), (1, 3)):
        yield measure(*args)


if __name__ == "__main__":
    write(rows())
