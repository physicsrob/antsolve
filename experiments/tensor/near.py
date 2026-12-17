"""Free-space electric and magnetic fields off the wire axes.

Only ordinary thin-wire sources with physical observations at or outside the
wire surface. No extension to arbitrary test points on or inside sources.
"""

import numpy as np

from .quadrature import K, legacy, rule
from .wire import FIELD_SCALE


def charge(g, abc, frequency_hz):
    """Line charge density from the center derivative and continuity, C/m."""
    return 1j * abc[1] / (frequency_hz * g.wavelength)


def fields(g, abc, points, *, order="legacy", nodes=48):
    """Project near E (V/m) and H (A/m) using physical positions in metres."""
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
        raise ValueError("Expected finite Cartesian positions in metres")
    u = g.direction
    delta = points[:, None, :] / g.wavelength - g.center
    z = (delta * u).sum(-1)
    perpendicular = delta - z[..., None] * u
    h = g.length / 2
    rho = np.linalg.norm(perpendicular, axis=-1)
    if np.any(rho < 1e-12) or np.any((rho < g.radius * (1 - 1e-10)) & (abs(z) <= h)):
        raise ValueError("On-axis or inside-wire points outside this test")
    unit = perpendicular / rho[..., None]
    a, b, c = abc
    # For the axial integral, use either historical segmentation or
    # independent Gauss quadrature under t = asinh((s-z)/rho).
    lo = np.arcsinh((-h - z) / rho)
    hi = np.arcsinh((h - z) / rho)
    half = (hi - lo) / 2
    mid = (hi + lo) / 2
    gauss, magnetic = 0j, 0j
    for node, weight in zip(*rule(nodes), strict=True):
        t = mid + node * half
        s = z + rho * np.sinh(t)
        distance = rho * np.cosh(t)
        wave = np.exp(-1j * K * distance)
        gauss = gauss + weight * wave
        current = a + b * np.sin(K * s) + c * np.cos(K * s)
        magnetic = magnetic + weight * current * wave * (1 + 1j * K * distance) / distance**2
    if order == "legacy":
        integral = legacy(np, z, rho, h, np.zeros_like(z, dtype=bool))
    elif order == "gauss":
        integral = gauss * half
    else:
        raise ValueError(order)
    axial = -(K**2) * a * integral
    radial = 0j
    for side in (-1, 1):
        s = side * h
        x = s - z
        dist = np.hypot(x, rho)
        green = np.exp(-1j * K * dist) / dist
        deriv = -green * (1 + 1j * K * dist) / dist**2
        phi = b * np.sin(K * s) + c * np.cos(K * s)
        slope = K * (b * np.cos(K * s) - c * np.sin(K * s))
        axial = axial + side * (slope * green - (a + phi) * x * deriv)
        radial = radial + side * (
            a * rho * deriv + (slope * x * green - phi * (green + x * x * deriv)) / rho
        )
    electric = FIELD_SCALE * (axial[..., None] * u + radial[..., None] * unit).sum(1) / g.wavelength
    hfield = ((half * magnetic)[..., None] * np.cross(u, perpendicular)).sum(1) / (
        4 * np.pi * g.wavelength
    )
    return electric, hfield
