"""Wire near fields and line charge density."""

import numpy as np
import torch

from .electric import electric
from .profile import NEC2
from .quadrature import integrate
from .wire import Geometry, dot


def charge(g, abc, frequency_hz):
    """Center line charge density in C/m from the sine coefficient in A."""
    return 1j * abc[1] / (frequency_hz * g.wavelength)


def _magnetic(z, rho, h, profile):
    """HSFLX azimuthal responses. Reflection of z reverses the sine term."""
    k = profile.two_pi
    sign = torch.where(z < 0, -1, 1)
    z = abs(z)
    z1, z2 = z + h, z - h
    sine, cosine = torch.sin(k * h), torch.cos(k * h)
    h0 = integrate(z, rho, h, torch.zeros_like(z, dtype=torch.bool), profile, magnetic=True)
    r1, r2 = torch.hypot(z1, rho), torch.hypot(z2, rho)
    e1, e2 = torch.exp(-1j * k * r1), torch.exp(-1j * k * r2)
    t1, t2 = z1 * e1 / r1, z2 * e2 / r2
    scale = -1j / (2 * k * rho)
    hs = scale * (cosine * (e2 - e1) - 1j * sine * (t2 + t1))
    hc = scale * (-sine * (e2 + e1) - 1j * cosine * (t2 - t1))

    # Small-angle form beyond a segment end.
    small = (z2 >= 1e-7) & (rho < 1e-3 * z2)
    z2 = torch.where(small, z2, 1.0)
    e1, e2 = (cosine + 1j * sine) / z2**2, (cosine - 1j * sine) / z1**2
    t1 = k * (1 / z1 - 1 / z2)
    t2 = torch.exp(-1j * k * z) * rho / 25.13274123
    hs = torch.where(small, t2 * (t1 + (e1 + e2) * sine), hs)
    hc = torch.where(small, t2 * (-1j * t1 + (e1 - e2) * cosine), hc)
    return h0, sign * hs, hc


def dx_curl(electric, points_in_metres, wavelength):
    """NEC2DX NHFLD for GN 2. Sample E in V/m and return H in A/m.

    The derivative uses normalized coordinates. The physical sampling
    distance changes with wavelength, but DELT in the denominator is fixed.
    """
    points = np.asarray(points_in_metres, dtype=float)
    delta = 1e-3
    step = delta * float(wavelength)
    if (points[:, 2] < step).any():
        raise ValueError("GN 2 magnetic-field stencil extends below ground")

    def difference(delta_xyz):
        return electric(points + delta_xyz) - electric(points - delta_xyz)

    dx, dy, dz = map(difference, np.eye(3) * step)
    curl = np.column_stack((dy[:, 2] - dz[:, 1], dz[:, 0] - dx[:, 2], dx[:, 1] - dy[:, 0]))
    return 4.2246e-4j * curl / (2 * delta)


def fields(g, abc, points, *, order="legacy", kh=1.0, profile=NEC2, plan=None, dx_ground_h=False):
    """Project physical wire currents onto Cartesian points in metres.

    Return host arrays E in V/m and H in A/m. Pass the wire plan for
    extended-kernel ends, KH and ground. Without it, assume ordinary
    free-space wires. Observations must be off-axis and outside the wires.
    For GN 2, dx_ground_h selects NEC2DX's NHFLD finite difference. The
    default follows the January 1981 listing's direct magnetic projection.
    """
    if order != "legacy":
        raise ValueError("only legacy quadrature is supported")
    points = np.asarray(points, dtype=float)
    if points.ndim != 2 or points.shape[1] != 3 or not np.isfinite(points).all():
        raise ValueError("expected finite Cartesian positions in metres")
    ground, ek_ends, device = -1, None, "cpu"
    if plan is not None:
        ground, ek_ends, device = plan.ground, plan.ek_ends, plan.alg.device
        kh, profile = plan.kh, plan.profile
    if ground != -1 and (points[:, 2] < 0).any():
        raise ValueError("near-field observation below ground")

    def real(value):
        return torch.as_tensor(value, device=device, dtype=torch.float64)

    g = Geometry(*map(real, (g.center, g.direction, g.length, g.radius, g.wavelength)))
    amplitudes = tuple(torch.as_tensor(v, device=device, dtype=torch.complex128) for v in abc)
    curl_h = ground == 2 and dx_ground_h
    if ground == 2:
        plan.sommerfeld.check_wavelength(g.wavelength)
    half = g.length / 2

    def ray(delta, u):
        z = dot(delta, u)
        perpendicular = delta - z[..., None] * u
        rho = torch.linalg.vector_norm(perpendicular, dim=-1)
        if (rho <= 1e-10).any() or ((rho < g.radius * (1 - 1e-10)) & (abs(z) <= half)).any():
            raise ValueError("near-field observation on the axis or inside a wire")
        unit = perpendicular / rho[..., None]
        responses = electric(
            z,
            rho,
            half,
            torch.zeros_like(z, dtype=torch.bool),
            kh,
            profile,
            radius=g.radius,
            ek_ends=ek_ends,
        )
        axial, radial = (
            sum(v * term for v, term in zip(amplitudes, basis)) for basis in zip(*responses)
        )
        e = axial[..., None] * u + radial[..., None] * unit
        constant = None
        if ground == 2:
            ez, er = responses[0]
            constant = ez[..., None] * u + er[..., None] * unit
        h = None
        if not curl_h:
            azimuthal = sum(
                v * term for v, term in zip(amplitudes, _magnetic(z, rho, half, profile))
            )
            h = azimuthal[..., None] * torch.linalg.cross(u[None, ...], unit)
        return e, h, constant

    def project(sample):
        xyz = real(sample)[:, None, :] / g.wavelength
        e, h, constant = ray(xyz - g.center, g.direction)
        if ground != -1:
            flip = real([1, 1, -1])
            delta, u = xyz - g.center * flip, g.direction * flip
            ei, hi, ki = ray(delta, u)
            if ground in (0, 2) and not curl_h:
                # HSFLD uses simple reflection for both finite ground modes.
                unit, tm, te = plan.image_factors(g, delta, torch.linalg.vector_norm(delta, dim=-1))
                hi = te[..., None] * hi + ((tm - te) * dot(hi, unit))[..., None] * unit
                if ground == 0:
                    ei = tm[..., None] * ei + ((te - tm) * dot(ei, unit))[..., None] * unit
            if ground == 2:
                # The off-wire observation radius AX in NEFLD is zero.
                soil = plan.sommerfeld
                correction = soil.correction(
                    delta, u[None, ...], real(0), g.length, constant - soil.frati * ki
                )
                ei = soil.frati * ei - sum(
                    a[..., None] * term for a, term in zip(amplitudes, correction.unbind(-2))
                )
            e = e - ei
            if not curl_h:
                h = h - hi

        def total(field):
            return (field.sum(1) / g.wavelength).detach().cpu().numpy()

        return total(e), None if curl_h else total(h)

    e, h = project(points)
    if curl_h:
        h = dx_curl(lambda sample: project(sample)[0], points, g.wavelength)
    return e, h
