"""Wire near fields and line charge density."""

import numpy as np
import torch

from . import exterior
from .domain import check_currents
from .electric import electric
from .profile import NEC2
from .quadrature import integrate
from .wire import Geometry, dot


def charge(g, abc, frequency_hz):
    """Center line charge density in C/m from the sine coefficient in A."""
    _, sine, _ = check_currents(abc, g.length.shape[-1])
    if torch.is_tensor(g.wavelength):
        frequency = torch.as_tensor(frequency_hz, device=g.wavelength.device, dtype=torch.float64)
    else:
        frequency = np.asarray(frequency_hz, dtype=np.float64)
    # Frequency indexes solutions. The last axis indexes segments.
    return 1j * sine / (frequency * g.wavelength)[..., None]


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


def _observation_radius(g, delta, z):
    """NEFLD and NHFLD choose one AX per observer, in segment order."""
    inside = (abs(z) <= 0.5001 * g.length) & (
        dot(delta, delta) - z.square() <= 0.9 * g.radius * g.radius
    )
    if not inside.any():
        return g.radius.new_zeros((len(delta), 1))
    found, first = inside.max(dim=-1, keepdim=True)
    return torch.where(found, g.radius[first], 0.0)


def fields(
    g,
    abc,
    points,
    *,
    order="legacy",
    kh=1.0,
    profile=NEC2,
    plan=None,
    dx_ground_h=False,
    only=None,
    integrated=False,
):
    """Project physical wire currents onto Cartesian points in metres.

    Return host arrays E in V/m and H in A/m for one solution. Pass the wire plan for
    extended-kernel ends, KH and ground. Without it, assume ordinary
    free-space wires. Points on and inside a wire use NEC-2's historical
    observation radius convention, without resolving conductor interiors.
    Set only="E" or "H" to skip the other field and return None in its slot.
    For GN 2, dx_ground_h selects NEC2DX's NHFLD finite difference. The
    default follows the January 1981 listing's direct magnetic projection.
    The integrated solver projects the actual current and charge for ordinary
    wire fields. EK and KH retain their specified electric field operators.
    """
    if order != "legacy":
        raise ValueError("only legacy quadrature is supported")
    if only not in (None, "E", "H"):
        raise ValueError("expected E or H")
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
    n = plan.n if plan is not None else g.length.numel()
    if (
        g.wavelength.ndim
        or g.center.shape != (n, 3)
        or g.direction.shape != (n, 3)
        or g.length.shape != (n,)
        or g.radius.shape != (n,)
        or len(amplitudes) != 3
        or any(v.shape != (n,) for v in amplitudes)
    ):
        raise ValueError("near fields require one unbatched geometry and current solution")
    curl_h = ground == 2 and dx_ground_h and only != "E"
    need_e = only != "H" or curl_h
    direct_h = only != "E" and not curl_h
    if ground == 2:
        plan.sommerfeld.check_wavelength(g.wavelength)
    half = g.length / 2

    def electric_ray(u, z, rho, axis, unit):
        if ek_ends is not None:
            # EKSCX divides by RHX at a non-extended end. Exact zeros
            # there give nonfinite native fields, even beyond the wire.
            ordinary = ~(ek_ends[-1] & ek_ends[1])
            near = True if kh is None else abs(z) < kh
            if (ordinary & (rho == 0) & near).any():
                raise ValueError("singular on-axis EK field beyond a wire junction")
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
        # Beyond a wire end the axial field remains finite at RH=0.
        # EFLD suppresses transverse terms and HSFLD skips the H integral.
        e = axial[..., None] * u + torch.where(axis, 0j, radial)[..., None] * unit
        constant = None
        if ground == 2:
            ez, er = responses[0]
            constant = ez[..., None] * u + torch.where(axis, 0j, er)[..., None] * unit
        return e, constant

    def host(x):
        return x.detach().resolve_conj().cpu().numpy()

    def ray(delta, u, z, ax):
        perpendicular = delta - z[..., None] * u
        rho2 = dot(perpendicular, perpendicular) + ax.square()
        rho = torch.sqrt(rho2)
        axis = rho <= 1e-10
        safe = torch.where(axis, 1.0, rho)
        unit = perpendicular / safe[..., None]
        e = constant = h = None
        line_e = integrated and need_e and ek_ends is None and kh is None
        if need_e and (not line_e or ground == 2):
            # GN 2 uses the constant-basis response to set the error budget
            # for integrating the additional soil field.
            e, constant = electric_ray(u, z, rho, axis, unit)
        if line_e or (integrated and direct_h):
            moments = exterior.components(
                host(z), host(rho2), host(half), np.stack([host(x) for x in amplitudes])
            )
            ez, er, ht = torch.as_tensor(moments, device=device).unbind()
            radial = torch.where(axis[..., None], 0.0, perpendicular)
            if line_e:
                e = ez[..., None] * u + er[..., None] * radial
            if direct_h:
                h = ht[..., None] * torch.linalg.cross(u[None, ...], radial)
        elif direct_h:
            azimuthal = sum(
                v * term for v, term in zip(amplitudes, _magnetic(z, safe, half, profile))
            )
            h = torch.where(axis, 0j, azimuthal)[..., None] * torch.linalg.cross(u[None, ...], unit)
        return e, h, constant, axis

    def project(sample):
        xyz = real(sample)[:, None, :] / g.wavelength
        delta = xyz - g.center
        z = dot(delta, g.direction)
        ax = _observation_radius(g, delta, z)
        e, h, constant, _ = ray(delta, g.direction, z, ax)
        if ground != -1:
            flip = real([1, 1, -1])
            delta, u = xyz - g.center * flip, g.direction * flip
            ei, hi, ki, image_axis = ray(delta, u, dot(delta, u), ax)
            if ground == 0 or (ground == 2 and direct_h):
                # HSFLD uses simple reflection for both finite ground modes.
                distance = torch.sqrt(dot(delta, delta) + ax.square())
                unit, tm, te = plan.image_factors(g, delta, distance)
                if direct_h:
                    hi = te[..., None] * hi + ((tm - te) * dot(hi, unit))[..., None] * unit
                if ground == 0 and need_e:
                    ei = tm[..., None] * ei + ((te - tm) * dot(ei, unit))[..., None] * unit
            if ground == 2 and need_e:
                soil = plan.sommerfeld
                correction = soil.correction(
                    delta, u[None, ...], ax, g.length, constant - soil.frati * ki
                )
                ei = soil.frati * ei - sum(
                    a[..., None] * term for a, term in zip(amplitudes, correction.unbind(-2))
                )
            if need_e:
                e = e - ei
            if direct_h:
                h = h - hi
                if not integrated:
                    # HSFLD also cancels the direct field on the image axis.
                    h = torch.where(image_axis[..., None], 0j, h)

        def total(field):
            return None if field is None else (field.sum(1) / g.wavelength).detach().cpu().numpy()

        return total(e), total(h)

    e, h = (None, None) if curl_h and only == "H" else project(points)
    if curl_h:
        h = dx_curl(lambda sample: project(sample)[0], points, g.wavelength)
    return e, h
