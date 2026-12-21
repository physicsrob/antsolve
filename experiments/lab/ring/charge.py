"""Three-dimensional Laplace single layers, with the loop azimuth integrated out."""

from dataclasses import dataclass

import numpy as np
from scipy.special import ellipe, ellipkm1, roots_legendre


def azimuth(radius, target, source, theta, delta, mode):
    """Integral of cos(m phi)/distance and its outward target derivative.

    theta is the target angle around the cross section. delta is the source
    angle minus theta. Keep the complementary elliptic parameter and the
    normal projection of a short chord without subtracting nearby points.
    """
    r = radius + target * np.cos(theta)
    s = radius + source * np.cos(theta + delta)
    chord = 4 * np.sin(delta / 2) ** 2
    d2 = (target - source) ** 2 + target * source * chord
    dd2 = 2 * (target - source) + source * chord
    q = d2 + 4 * r * s
    dq = dd2 + 4 * s * np.cos(theta)
    h = d2 / q
    dh = (dd2 - h * dq) / q
    p = 1 - h
    k, e = ellipkm1(h), ellipe(p)
    dk = (k - e / h) / (2 * p)
    if mode == 0:
        moment, derivative = k, dk
    elif mode == 1:
        de = (k - e) / (2 * p)
        moment = ((1 + h) * k - 2 * e) / p
        derivative = (k + (1 + h) * dk - 2 * de + moment) / p
    else:
        raise ValueError("available harmonics are 0 and 1")
    factor = 4 / np.sqrt(q)
    return factor * moment, factor * (derivative * dh - 0.5 * moment * dq / q)


def _layer(radius, target, source, theta, harmonics, rule, mode):
    """Map cosine coefficients to potential and mean normal derivative."""
    nodes, weights = rule
    delta = np.pi * nodes**4
    weight = 4 * np.pi * nodes**3 * weights
    delta = np.r_[-delta, delta]
    angle = theta[:, None] + delta
    evaluate = np.cos(angle[:, :, None] * harmonics)
    # Physical source area per dtheta dphi includes the long way around.
    area = source * (radius + source * np.cos(angle))
    evaluate *= (area * np.tile(weight, 2) / (4 * np.pi))[:, :, None]
    return tuple(
        np.einsum("ij,ijk->ik", kernel, evaluate)
        for kernel in azimuth(radius, target, source, theta[:, None], delta, mode)
    )


@dataclass(frozen=True)
class Response:
    g: float
    h: float
    relaxed: float
    charge_cosine: float
    asymmetry: float
    minimum_energy: float


def response(radius, epsilon, *, size, order, mode=1, outer=2.0):
    """One circular bend in units of the inner cylindrical sheet radius."""
    if not (1 < outer < radius and epsilon >= 1 and size >= 8 and order >= size):
        raise ValueError("outside the real, nested two-surface control")
    nodes, weights = roots_legendre(order)
    rule = (nodes / 2 + 0.5, weights / 2)
    harmonics = np.arange(size)
    theta = np.pi * (harmonics + 0.5) / size
    basis = np.cos(theta[:, None] * harmonics)
    surfaces = (1.0, outer)
    inner = (1.0, epsilon)
    outside = (epsilon, 1.0)
    jump = []
    trace = []
    for i, target in enumerate(surfaces):
        row = []
        for j, source in enumerate(surfaces):
            potential, derivative = _layer(radius, target, source, theta, harmonics, rule, mode)
            if i == 0:
                trace.append(potential)
            # dV_in = dV_avg + sigma/2, dV_out = dV_avg - sigma/2.
            entry = (inner[i] - outside[i]) * derivative
            if i == j:
                entry += 0.5 * (inner[i] + outside[i]) * basis
            row.append(entry)
        jump.append(row)
    # Each right-hand side is one angular mode of free charge on rho = 1.
    free = np.vstack((basis, np.zeros_like(basis)))
    layers = np.linalg.solve(np.block(jump), free)
    potential = np.hstack(trace) @ layers
    area = (1 + np.cos(theta) / radius) / size
    work = (basis.T * area) @ potential
    g = work[0, 0]
    h = 2 * basis[:, 1] @ potential[:, 0] / size
    # Minimize free-charge energy at fixed total per unit arc. The
    # stationarity condition is constant potential around the section.
    coefficients = np.linalg.solve(potential, np.ones(size))
    relaxed = 1 / (area @ (basis @ coefficients))
    low = work[:6, :6]
    return Response(
        g,
        h,
        relaxed,
        coefficients[1] * relaxed,
        np.max(np.abs(low - low.T)),
        np.min(np.linalg.eigvalsh((low + low.T) / 2)),
    )
