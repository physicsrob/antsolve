"""Complex far fields of distributed wire currents in paired directions."""

from math import pi

import torch

from necneo.kernels import NEC2

K = NEC2.two_pi
ETA = NEC2.eta


def _sinc(x):
    """sin(x)/x with finite curvature at broadside and endfire."""
    # torch.sinc's double backward can divide by zero. Mask its argument
    # before evaluation and supply the exact value, slope and curvature there.
    zero = x == 0
    regular = torch.sinc(torch.where(zero, 1.0, x) / pi)
    return torch.where(zero, 1 - x.square() / 6, regular)


def _linear(endpoints, x):
    # Integrate a linearly varying current against exp(i x u) on -1 < u < 1.
    left, right = endpoints.unbind(-1)
    small = x.abs() < 0.03
    sin_moment = torch.where(
        small,
        x * (1 / 3 + x**2 * (-1 / 30 + x**2 * (1 / 840 - x**2 / 45360))),
        (torch.sin(x) - x * torch.cos(x)) / torch.where(small, 1, x**2),
    )
    return ((right + left) * _sinc(x) + 1j * (right - left) * sin_moment) / 2


def _ring(g, mu):
    # J0(ka sqrt(1-mu²)), differentiable at endfire. At ka <= 0.1 the
    # first omitted term is smaller than 5e-22 in magnitude.
    if K * g.radius.max() > 0.1:
        raise ValueError("ring series is restricted to ka <= 0.1")
    y = (0.5 * K * g.radius) ** 2 * (1 - mu.square())
    return 1 + y * (-1 + y * (1 / 4 + y * (-1 / 36 + y * (1 / 576 - y / 14400))))


def field(g, theta, phi, *, abc=None, endpoints=None, tube=False, image_factors=None):
    """Return paired (r E_theta, r E_phi) phasors in volts for radian directions."""
    if (abc is None) == (endpoints is None):
        raise ValueError("expected one current representation")
    theta, phi = torch.broadcast_tensors(
        *[torch.as_tensor(v, dtype=g.length.dtype, device=g.length.device) for v in (theta, phi)]
    )
    st, ct, sp, cp = theta.sin(), theta.cos(), phi.sin(), phi.cos()
    ray = torch.stack((st * cp, st * sp, ct), -1)
    theta_hat = torch.stack((ct * cp, ct * sp, -st), -1)
    phi_hat = torch.stack((-sp, cp, 0 * sp), -1)
    mu = ray @ g.direction.T
    h = K * g.length / 2
    x = h * mu
    if abc is None:
        moment = _linear(endpoints, x)
    else:
        a, b, c = abc
        plus, minus = _sinc(h + x), _sinc(h - x)
        moment = a * _sinc(x) + (c * (plus + minus) - 1j * b * (plus - minus)) / 2
    if tube:
        moment = moment * _ring(g, mu)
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
