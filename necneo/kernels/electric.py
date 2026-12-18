"""Projected wire fields shared by matrix assembly and near-field observation."""

import torch

from .quadrature import integrate


def _green(x, rho, k):
    r2 = x**2 + rho**2
    r = torch.sqrt(r2)
    q = k * r
    green = torch.exp(-1j * q) / r
    p1 = 1 + 1j * q
    deriv = -green * p1 / r2
    return r2, q, green, p1, deriv


def _end(x, rho, k, radius, extended, actual):
    """GX and GXX end terms. GX always uses the actual radial distance."""
    r2, q, green, p1, deriv = _green(x, rho, k)
    if actual is None:
        g, d, r = green, deriv, rho
    else:
        _, _, g, _, d = _green(x, actual, k)
        r = actual
    ordinary = g, x * d, g / r, d * x / r, d * r
    if extended is None:
        return (*ordinary, 0)

    p2 = 3 * p1 - q**2
    p3 = (6 + 1j * q) * q**2 - 15 * p1
    u = radius**2 / (2 * r2)
    w = u * rho**2 / (2 * r2)
    fr = green * (1 + w * p2)
    fz = fr - green * u * p1
    dr = deriv + green * w * p3 / r2
    adjust = green * u * p2 / r2
    axial = (dr + adjust) * x
    radial = (dr + 2 * adjust) * rho
    fr, dr = fr / rho, dr * x / rho
    if actual is not None:
        # GXX, IRA=1. Off-axis points beyond a segment end can be
        # closer to its axis than the wire radius.
        inner = actual < rho
        slope = 0.5 * radius * green * p2 / r2**2
        fr = torch.where(inner, 0.5 * radius * deriv, fr)
        dr = torch.where(inner, slope * x, dr)
        radial = torch.where(inner, rho**2 * slope + radius * deriv, radial)
    corrected = fz, axial, fr, dr, radial
    values = tuple(torch.where(extended, new, old) for old, new in zip(ordinary, corrected))
    return (*values, torch.where(extended, x * deriv, 0j))


def current_element(z, rho, r, profile):
    """Unit-moment limit of EFLD used at and beyond the KH cutoff."""
    k = profile.two_pi
    kr = k * r
    factor = profile.eta * torch.exp(-1j * kr) / (k * r**2)
    longitudinal = factor * (z / r) * (1 - 1j / kr)
    transverse = factor * (rho / r) * (1 + 1j * (kr - 1 / kr)) / 2
    ez = (longitudinal * z - transverse * rho) / r
    er = (longitudinal * rho + transverse * z) / r
    return ez, er


def electric(z, rho, h, diagonal, kh, profile, *, radius=None, ek_ends=None, line_integral=None):
    """EFLD responses to constant, sine and cosine currents.

    Return (axial, radial) pairs. The observation radius is already included
    in rho. Lengths are in wavelengths, h is half the source length.
    An optional line integral evaluates exp(-ikR)/R over the full source
    from the axial offset, effective radius and half length.
    """
    # A batch of radii alone adds axes to rho but leaves z unbatched.
    z, rho = torch.broadcast_tensors(z, rho)
    k = profile.two_pi
    sin, cos = torch.sin(k * h), torch.cos(k * h)
    r = torch.sqrt(z**2 + rho**2)
    far = r >= kh if kh is not None else torch.zeros_like(z, dtype=torch.bool)
    effective = rho
    actual = None
    if ek_ends is not None and (rho < radius).any():
        # EKSCX interchanges the two radii only for the extended terms.
        actual = rho
        inner = rho < radius
        effective, radius = torch.where(inner, radius, rho), torch.where(inner, rho, radius)
    if line_integral is None:
        integral = integrate(z, effective, torch.where(far, 0, h), diagonal, profile)
    else:
        integral = line_integral(z, effective, h)
    correction = (profile.pi * radius) ** 2 if ek_ends is not None else 0
    az = -(k**2) * integral * (1 - correction)
    ar = bz = br = cz = cr = 0
    for side in (-1, 1):
        x = side * h - z
        extend = None if ek_ends is None else ek_ends[side]
        fz, dz, fr, dr, radial, end = _end(x, effective, k, radius, extend, actual)
        az = az + side * (correction * end - dz)
        ar = ar + side * radial
        bz = bz + side * k * cos * fz - sin * dz
        br = br + side * k * cos * x * fr - sin * (fr + x * dr)
        cz = cz - k * sin * fz - side * cos * dz
        cr = cr - k * sin * x * fr - side * cos * (fr + x * dr)

    # At and beyond KH replace the segment by a lumped current element.
    ez, er = current_element(z, rho, r, profile)
    scale = 1j * profile.field_scale

    def pair(axial, radial, weight):
        return (
            torch.where(far, ez * weight, scale * axial),
            torch.where(far, er * weight, scale * radial),
        )

    return pair(az, ar, 2 * h), pair(bz, br, 0), pair(cz, cr, sin / profile.pi)
