"""Complex far fields of distributed wire currents in paired directions."""

from math import pi

import torch

from ..kernels import NEC2

K = NEC2.two_pi
ETA = NEC2.eta


def _sinc(x):
    """sin(x)/x with finite curvature at broadside and endfire."""
    # torch.sinc's double backward can divide by zero. Mask its argument
    # before evaluation and supply the exact value, slope and curvature there.
    zero = x == 0
    regular = torch.sinc(torch.where(zero, 1.0, x) / pi)
    return torch.where(zero, 1 - x.square() / 6, regular)


def field(g, theta, phi, *, abc, image_factors=None):
    """Return paired (r E_theta, r E_phi) phasors in volts for radian directions."""
    theta, phi = torch.broadcast_tensors(
        *[torch.as_tensor(v, dtype=g.length.dtype, device=g.length.device) for v in (theta, phi)]
    )
    st, ct, sp, cp = theta.sin(), theta.cos(), phi.sin(), phi.cos()
    ray = torch.stack((st * cp, st * sp, ct), -1)
    theta_hat = torch.stack((ct * cp, ct * sp, -st), -1)
    phi_hat = torch.stack((-sp, cp, 0 * sp), -1)
    h = K * g.length / 2
    x = h * (ray @ g.direction.T)
    a, b, c = abc
    plus, minus = _sinc(h + x), _sinc(h - x)
    moment = a * _sinc(x) + (c * (plus + minus) - 1j * b * (plus - minus)) / 2
    current = g.length * moment * torch.exp(1j * K * (ray @ g.center.T))
    if image_factors is not None:
        # Each segment can reflect off a different medium. Sum each polarization
        # only after its complex reflection coefficient and delay are applied.
        return (
            -1j
            * ETA
            * K
            / (4 * pi)
            * torch.stack(
                [
                    (((current * factor) @ g.direction.to(current.dtype)) * t).sum(-1)
                    for factor, t in zip(image_factors, (theta_hat, phi_hat), strict=True)
                ],
                -1,
            )
        )
    vector = (-1j * ETA * K / (4 * pi)) * (current @ g.direction.to(current.dtype))
    return torch.stack([(vector * t).sum(-1) for t in (theta_hat, phi_hat)], -1)
