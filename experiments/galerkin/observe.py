"""Port work and independent sphere power for the research comparisons."""

from math import pi

import torch

from compatibility.validation.mesh.evaluate import sphere
from antsolve.solvers.fields import ETA, K, field


def _power(g, order, currents):
    theta, phi, weights = sphere(order)
    values = field(g, theta, phi, **currents)
    density = values.abs().square().sum(-1) / (2 * ETA)
    return density @ density.new_tensor(weights)


def metrics(plan, g, *, abc=None, endpoints=None, tube=False, phi90=0.0):
    """Read the same voltage, work and far-field observables from every solve."""
    if abs(plan.voltage.sum() - 1) > 1e-12:
        raise ValueError("the study uses 1 V total")
    if abc is None:
        center = mean = endpoints.mean(-1)
    else:
        a, _, c = abc
        center = a + c
        mean = a + c * torch.sinc(K * g.length / (2 * pi))
    currents = dict(abc=abc, endpoints=endpoints, tube=tube)
    current = torch.vdot(plan.voltage, mean)
    mid = torch.vdot(plan.voltage, center)
    z, zmid = 1 / current, 1 / mid
    power, power_mid = current.real / 2, mid.real / 2
    low, far = (_power(g, order, currents) for order in (12, 24))
    e = field(g, [pi / 2, pi / 4], [phi90, 0], **currents)
    out = dict(
        r_ohm=z.real,
        x_ohm=z.imag,
        center_r_ohm=zmid.real,
        center_x_ohm=zmid.imag,
        accepted_w=power,
        center_w=power_mid,
        radiated_w=far,
        radiated12_w=low,
        defect_pp=100 * (far / power - 1),
        center_defect_pp=100 * (far / power_mid - 1),
        peak_center_a=center.abs().max(),
    )
    for name, val in zip(("90", "45"), e, strict=True):
        for axis, component in zip(("theta", "phi"), val, strict=True):
            out[f"{axis}{name}_real_v"] = component.real
            out[f"{axis}{name}_imag_v"] = component.imag
        gain = 4 * pi * val.abs().square().sum() / (2 * ETA * power)
        out[f"gain{name}_dbi"] = 10 * gain.log10()
    return {name: val.item() for name, val in out.items()}
