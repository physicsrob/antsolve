"""Physical gradient checks at simultaneous kernel and ground transitions."""

from dataclasses import replace

import torch

from tests.reference.ground import SCREEN, _elbow

from .control import LineControl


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
    measure = elbow(ground, table, LineControl())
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
