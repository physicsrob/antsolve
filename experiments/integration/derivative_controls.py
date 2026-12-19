"""Physical gradient checks at simultaneous kernel and ground transitions."""

import csv
import sys
from dataclasses import replace

import torch

from necneo import Galerkin
from necneo.kernels import somnec
from tests.test_solver_combinations import _elbow
from tests.test_solver_ground_integrals import SCREEN, SOMMERFELD


def elbow(ground, table, solver):
    """Move a loaded elbow through a screen rim or the Sommerfeld/Norton switch."""
    wires, sampling, conditions, _ = _elbow(ground, table=table)
    feed = sampling.voltage_on_segment(4, 1)
    axis = torch.eye(3, dtype=torch.float64)[0 if ground == SCREEN else 2]

    def measurements(x):
        body = replace(
            wires,
            points_m=tuple(p + axis * x[2] for p in wires.points_m),
            radii_m=tuple(x[:2] * 0.001),
        )
        system = solver.prepare(body, sampling, 299.8e6, conditions=conditions)
        answer = system.excite((feed,))
        z = 1 / answer.port_currents_a[0]
        return torch.stack((z.real, z.imag, 1000 * answer.loss_w))

    return measurements


def check(ground, table):
    measure = elbow(ground, table, Galerkin(integration="edges"))
    x = torch.tensor([3.0, 0.7, 0.002], dtype=torch.float64, requires_grad=True)
    jac = torch.autograd.functional.jacobian(measure, x)
    with torch.no_grad():
        steps = x.new_tensor([1e-4, 1e-4, 2e-6])
        diff = torch.stack(
            [
                (measure(x + d) - measure(x - d)) / (2 * h)
                for d, h in zip(steps.diag(), steps, strict=True)
            ],
            1,
        )
    with torch.autograd.forward_ad.dual_level():
        v = x.new_tensor([1.0, 0.7, 0.03])
        live = torch.autograd.forward_ad.make_dual(x.detach(), v)
        _, tangent = torch.autograd.forward_ad.unpack_dual(measure(live))
    return jac, diff, jac @ v, tangent


def gradients():
    table = somnec.generate(13, 0.005, 299.8)
    for ground in (SCREEN, SOMMERFELD):
        jac, diff, reverse, forward = check(ground, table)
        inputs = ("radius_1_mm", "radius_2_mm", "offset_m" if ground == SCREEN else "height_m")
        for i, label in enumerate(("R_ohm", "X_ohm", "loss_mW")):
            for j, dim in enumerate(inputs):
                yield ground[:4], label, dim, jac[i, j].item(), diff[
                    i, j
                ].item(), "central difference"
            yield ground[:4], label, "directional", reverse[i].item(), forward[
                i
            ].item(), "forward AD"


if __name__ == "__main__":
    rows = csv.writer(sys.stdout, lineterminator="\n")
    rows.writerow(("ground", "measurement", "variable", "reverse_ad", "control", "method"))
    rows.writerows(gradients())
