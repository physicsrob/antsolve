"""Numerical power integrals for field and conservation tests."""

from functools import cache
from math import pi

import numpy as np
import torch

from antsolve.kernels import NEC2 as constants


@cache
def sphere(order):
    u, weights = np.polynomial.legendre.leggauss(order)
    width = 2 * order
    return (
        np.repeat(np.arccos(u), width),
        np.tile(np.arange(width) * pi / order, order),
        np.repeat(weights, width) * pi / order,
    )


def field_power(response, n, above=False):
    """Gauss in cos(theta) and uniform azimuth. Even n splits a PEC image exactly in half."""
    theta, phi, weights = sphere(n)
    if above:
        # leggauss returns ascending cos(theta). Keep the upper hemisphere.
        theta, phi, weights = (x[-n * n :] for x in (theta, phi, weights))
    chunk = max(1, 131072 // max(1, len(response.segment_currents_a)))
    watts = 0.0
    for start in range(0, len(theta), chunk):
        rows = slice(start, start + chunk)
        et, ep = response.far_field(torch.from_numpy(theta[rows]), torch.from_numpy(phi[rows]))
        watts += (torch.from_numpy(weights[rows]) @ (et.abs().square() + ep.abs().square())).item()
    return watts / (2 * constants.eta)
