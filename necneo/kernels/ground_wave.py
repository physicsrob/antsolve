"""Wire fields at cylindrical RP 1 observations (GFLD, GWAVE)."""

import torch

from .ground import _fbar


def _sinc(x, small):
    return torch.where(small, 1 - x * x / 6, torch.sin(x) / torch.where(small, 1, x))


def _ray(g, abc, dx, dy, height, sign, profile):
    """Integrated current times phase for the segment or its image."""
    x, y, z = g.center.unbind(-1)
    vx, vy, vz = g.direction.unbind(-1)
    dz = height - sign * z
    r = torch.sqrt(dx * dx + dy * dy + dz * dz)
    if (r == 0).any():
        raise ValueError("RP 1 observation at a segment center or its image")
    nx, ny, nz = dx / r, dy / r, dz / r
    omega = -(nx * vx + ny * vy + nz * vz * sign)
    el = profile.pi * g.length
    arg = omega * el
    top, bottom = el + arg, el - arg
    plus = _sinc(top, abs(top) < 1e-7)
    minus = _sinc(bottom, abs(bottom) < 1e-7)
    a, b, c = abc
    moment = el * (
        2 * a * _sinc(arg, abs(omega) < 1e-7) - 1j * b * (minus - plus) + c * (minus + plus)
    )
    phase = profile.two_pi * (x * nx + y * ny + z * nz * sign)
    current = torch.exp(1j * phase) * moment / (profile.two_pi * r)
    s = dz / r
    c2 = torch.clamp_min(1 - s * s, 1e-20)
    rk = -1j * profile.two_pi * r
    return current, s, c2, rk, (1 - 1 / rk) / rk


def _gwave(direct, image, u):
    """GWAVE fields ERV, EZV, ERH, EZH and EPH of a current element.

    The direct and image rays have distinct current moments. Unlike the
    GN 2 matrix correction, the full fields include the direct ray and
    have no quasi-static image term subtracted.
    """
    x1, s1, c1_sq, _, t3 = direct
    x2, s, c2, rk, t4 = image
    c = torch.sqrt(c2)
    u2 = u * u
    t1 = 1 - u2 * c2
    t2 = torch.sqrt(t1)
    rv = (s - u * t2) / (s + u * t2)
    omr = 1 - rv
    rh = (t2 - u * s) / (t2 + u * s)
    f = _fbar(2 * rk * u2 * t1 / (c2 * omr**2))
    g = _fbar(2 * rk * t1 / (u2 * c2 * (1 + rh) ** 2))

    # GWAVE's ECON is independent of the FFLD and EFLD constants.
    scale = -188.367j
    ezv = scale * (
        x1 * (c1_sq - t3 * (1 - 3 * s1**2))
        + x2 * (c2 * (rv + omr * f) - 2 * u * t2 * s / rk - t4 * (1 - 3 * s**2))
    )
    a = x1 * s1 * torch.sqrt(c1_sq) * (1 - 3 * t3)
    b = x2 * c * (rv * s - omr * u * t2 * f + omr * (s + 0.5 * u * t2) / rk - 3 * s * t4)
    erv = -scale * (a + b)
    ezh = -scale * (a - b)
    common = t4 * (1 - u2 * (1 + rv) - u2 * omr * f)
    transient = u2 * omr * (f * (u2 * t1 - s**2 - 1 / rk) + 1 / rk)
    erh = scale * (
        x1 * (s1**2 - t3 * (1 - 3 * c1_sq))
        + x2
        * (-rv * s**2 - u2 * t1 * omr * f + (1 - 3 * c2) * common + c2 * (1 - 1 / rk) * transient)
    )
    eph = -scale * (x1 * (1 - t3) + x2 * (-rh + (rh + 1) * g + common + 0.5 * transient / rk))
    return erv, ezv, erh, ezh, eph


def _norton(g, abc, rho, phi, height, r, u, profile):
    cp, sp = torch.cos(phi), torch.sin(phi)
    dx = (rho * cp)[:, None] - g.center[:, 0]
    dy = (rho * sp)[:, None] - g.center[:, 1]
    direct = _ray(g, abc, dx, dy, height[:, None], 1, profile)
    image = _ray(g, abc, dx, dy, height[:, None], -1, profile)
    erv, ezv, erh, ezh, eph = _gwave(direct, image, u)

    # Horizontal radial and azimuthal projections at each segment. GFLD
    # uses 1-vz^2 directly for a nearly vertical wire.
    h2 = dx * dx + dy * dy
    axis = h2 < 1e-12
    h = torch.sqrt(torch.where(axis, 1, h2))
    rx, ry = torch.where(axis, 1, dx / h), torch.where(axis, 0, dy / h)
    vx, vy, vz = g.direction.unbind(-1)
    calp = 1 - vz * vz
    radial = torch.where(calp < 1e-6, rx * calp, rx * vx + ry * vy)
    azimuth = torch.where(calp < 1e-6, ry * calp, ry * vx - rx * vy)
    er = erh * radial + erv * vz
    ep = eph * azimuth
    ex = (er * rx - ep * ry).sum(-1)
    ey = (er * ry + ep * rx).sum(-1)
    ez = (ezh * radial + ezv * vz).sum(-1)
    horizontal = ex * cp + ey * sp
    return (
        (horizontal * height - ez * rho) / r,
        -ex * sp + ey * cp,
        (horizontal * rho + ez * height) / r,
    )


def field(plan, geom, abc, rho, phi, height, *, space_field=None):
    """Return complex (Etheta, Ephi, Er) in V/m for a single wire solution.

    The three observation coordinates broadcast. Rho and height use metres,
    phi uses radians, and abc contains the Plan.currents coefficients in A.
    An optional space_field(theta, phi) returns the solved structure's rE in V.
    """
    if geom.center.ndim != 2 or geom.wavelength.ndim or any(a.ndim != 1 for a in abc):
        raise ValueError("RP 1 requires one wire solution at a time")
    rho, phi, height = torch.broadcast_tensors(*map(plan.alg.arr, (rho, phi, height)))
    shape = rho.shape
    wave = geom.wavelength
    rho, phi, height = rho.reshape(-1) / wave, phi.reshape(-1), height.reshape(-1) / wave
    r = torch.sqrt(rho * rho + height * height)
    if (r == 0).any():
        raise ValueError("RP 1 has zero observation range")
    # CABC stores basis amplitudes per wavelength. RDPAT prints GFLD
    # directly, without the ordinary far-field multiplication by WLAM.
    scaled = tuple(value / wave for value in abc)
    space = torch.ones_like(r, dtype=torch.bool)
    u = None
    if plan.ground == 2:
        plan.sommerfeld.check_wavelength(wave)
        u = wave.new_tensor(plan.sommerfeld.u, dtype=torch.complex128)
    elif plan.ground == 0:
        eps, sigma = plan.soil
        u = 1 / torch.sqrt(eps - 1j * sigma * wave * plan.profile.soil_loss)
    if u is not None:
        space = (r > 1e5) | (abs(u) > 0.5)
    result = r.new_empty((3, r.numel()), dtype=torch.complex128)
    if space.any():
        z = height[space]
        horizon = z < 1e-20
        theta = torch.where(
            horizon, plan.profile.pi * 0.5, torch.atan(rho[space] / torch.where(horizon, 1, z))
        )
        if space_field is None:
            et, ep = plan.field(geom, scaled, theta, phi[space])
        else:
            et, ep = (component / wave for component in space_field(theta, phi[space]))
        result[:, space] = torch.stack((et, ep, torch.zeros_like(et))) / r[space]
    if u is not None and (~space).any():
        coords = (a[~space] for a in (rho, phi, height, r))
        result[:, ~space] = torch.stack(_norton(geom, scaled, *coords, u, plan.profile))
    phase = torch.exp(-1j * plan.profile.two_pi * r)
    return tuple(component.reshape(shape) for component in (result * phase).unbind(0))
