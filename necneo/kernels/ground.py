"""NEC-2 Sommerfeld/Norton wire fields (GN 2).

All distances are in wavelengths. EFLD already includes the direct field and
the image scaled by -FRATI. The correction here is the remaining ground field.
"""

import cmath
import math
import warnings

import torch

from .somnec import GroundTable, generate, interpolate, matches


def _fbar(p):
    """Sommerfeld attenuation at complex numerical distance p (FBAR)."""
    root_pi = 1.772453851
    z = 1j * torch.sqrt(p)
    result = torch.empty_like(z)
    series = abs(z) <= 3
    x = z[series]
    if x.numel():
        square = x * x
        power = total = x
        active = torch.ones_like(x, dtype=torch.bool)
        for i in range(1, 101):
            power = -power * square / i
            term = power / (2 * i + 1)
            total = torch.where(active, total + term, total)
            active = active & (abs(term) >= 1e-6 * abs(total))
            if not active.any():
                break
        result[series] = 1 - (1 - total * 1.128379167) * x * torch.exp(square) * root_pi
    x = z[~series]
    if x.numel():
        factor = 0.5 / (x * x)
        total, term = 0, 1
        for i in range(1, 7):
            term = -term * (2 * i - 1) * factor
            total = total + term
        # FBAR reverses the root on the left half-plane. Mask before
        # exponentiation to avoid overflow for the unused right half.
        reversed_root = torch.where(x.real < 0, -x, 0j)
        result[~series] = 2 * root_pi * reversed_root * torch.exp(reversed_root**2) - total
    return result


def _norton(r, rho, z, k, u, frati):
    """GWAVE with only its image ray, then SFLDS image subtraction.

    GWAVE and SFLDS use independent constants -188.367j and -4.77134j.
    The vertical field from a horizontal source is -ERV for this ray.
    """
    s = z / r
    s2 = s * s
    c2 = torch.clamp_min(1 - s2, 1e-20)
    c = torch.sqrt(c2)
    rk = -1j * k * r
    inv = 1 / rk
    phase = torch.exp(rk)
    u2 = u * u
    t1 = 1 - u2 * c2
    t2 = torch.sqrt(t1)
    t4 = (1 - inv) * inv
    rv = (s - u * t2) / (s + u * t2)
    omr = 1 - rv
    rh = (t2 - u * s) / (t2 + u * s)
    f = _fbar(2 * rk * u2 * t1 / (c2 * omr**2))
    g = _fbar(2 * rk * t1 / (u2 * c2 * (1 + rh) ** 2))

    common = t4 * (1 - u2 * (1 + rv) - u2 * omr * f)
    transient = u2 * omr * (f * (u2 * t1 - s2 - inv) + inv)
    scale = -188.367j * phase / r
    ezv = scale * (c2 * (rv + omr * f) - 2 * u * t2 * s * inv - t4 * (1 - 3 * s2))
    erv = -scale * c * (rv * s - omr * u * t2 * f + omr * (s + 0.5 * u * t2) * inv - 3 * s * t4)
    erh = scale * (
        -rv * s2 - u2 * t1 * omr * f + (1 - 3 * c2) * common + c2 * (1 - inv) * transient
    )
    eph = -scale * (-rh + (rh + 1) * g + common + 0.5 * transient * inv)

    et = -4.77134j * frati * phase / r**3
    er = 2 * et * (1 - rk)
    et = et * (1 + rk**2 - rk)
    hrv = (er + et) * rho * z / r**2
    hzv = (z**2 * er - rho**2 * et) / r**2
    hrh = (rho**2 * er - z**2 * et) / r**2
    return erv - hrv, ezv - hzv, erh + hrh, eph + et


def _romberg(length, dmin, sample, profile):
    """ROM2 for a flat list of near pairs, each with its own interval width.

    The error test compares norms of the three Cartesian constant-current
    components. The selected rule integrates all nine components together.
    """
    result = length.new_zeros((length.numel(), 3, 3), dtype=torch.complex128)
    ids = torch.arange(length.numel(), device=length.device)
    pos = -length / 2
    count = torch.ones_like(ids)
    score = torch.zeros_like(ids)

    def good(a, b, floor):
        n1 = torch.linalg.vector_norm(a[:, 0], dim=-1)
        n2 = torch.linalg.vector_norm(b[:, 0], dim=-1)
        scale = torch.maximum(n2, floor)
        return (scale < 1e-37) | (abs(n1 - n2) <= profile.romberg_tolerance * scale)

    while ids.numel():
        span = length[ids]
        width = torch.minimum(span / count, span / 2 - pos)
        w = width[:, None, None]
        ends = sample(ids, pos) + sample(ids, pos + width)
        mid = sample(ids, pos + width / 2)
        t00 = w * ends / 2
        t01 = (t00 + w * mid) / 2
        t10 = (4 * t01 - t00) / 3
        early = good(t01, t10, dmin[ids])
        accept = early.clone()
        value = t10
        (refine,) = torch.where(~early)
        if refine.numel():
            j = ids[refine]
            p, h = pos[refine], width[refine]
            quarters = sample(j, p + h / 4) + sample(j, p + 3 * h / 4)
            t02 = (t01[refine] + w[refine] * quarters / 2) / 2
            t11 = (4 * t02 - t01[refine]) / 3
            t20 = (16 * t11 - t10[refine]) / 15
            ok = good(t11, t20, dmin[j])
            limited = count[refine] >= profile.romberg_limit
            if (limited & ~ok).any():
                warnings.warn("GN 2 ROM2 step size limited", RuntimeWarning, stacklevel=2)
                score[refine[~ok]] = 0
            accept[refine] = ok | limited
            value = value.index_copy(0, refine, t20)
        result = result.index_add(0, ids[accept], value[accept])
        pos = torch.where(accept, pos + width, pos)
        score = torch.where(accept, score + 1 + early, 0)
        grow = (score >= 4) & (count > 1)
        count = torch.where(accept, torch.where(grow, count // 2, count), count * 2)
        score = torch.where(grow, 1, score)
        active = span / 2 - pos > span / (1e4 * profile.romberg_limit)
        ids, pos, count, score = (x[active] for x in (ids, pos, count, score))
    return result


def _source_axes(v):
    """Horizontal direction of each source. Vertical wires use the x axis."""
    x, y = v[..., 0], v[..., 1]
    sn = torch.linalg.vector_norm(v[..., :2], dim=-1)
    vertical = sn < 1e-5
    denom = torch.where(vertical, 1.0, sn)
    return (
        torch.where(vertical, 0.0, sn),
        torch.where(vertical, 1.0, x / denom),
        torch.where(vertical, 0.0, y / denom),
    )


def _shift(d, v, radius, xsn, ysn):
    """Displace the observer by its wire radius as in EFLD."""
    normal = torch.linalg.cross(v, d)
    norm2 = (normal * normal).sum(-1)
    aligned = norm2 <= 1e-10
    scale = torch.where(normal[..., 2] < 0, -radius, radius)
    scale = scale / torch.sqrt(torch.where(aligned, 1.0, norm2))
    transverse = torch.stack((-ysn, xsn, 0 * xsn), dim=-1)
    return d + torch.where(
        aligned[..., None], radius[..., None] * transverse, scale[..., None] * normal
    )


def _cartesian(ray, axis, fields):
    """SFLDS cylindrical components resolved in Cartesian coordinates."""
    x, y, z = ray.unbind(-1)
    sn, xsn, ysn, vertical = axis.unbind(-1)
    rho = torch.linalg.vector_norm(ray[:, :2], dim=-1)
    r = torch.linalg.vector_norm(ray, dim=-1)
    denom = torch.where(rho > 0, rho, 1.0)
    rx = torch.where(rho > 0, x / denom, 1.0)
    ry = y / denom
    cp, sp = rx * xsn + ry * ysn, ry * xsn - rx * ysn
    cp, sp = torch.where(abs(cp) < 1e-10, 0, cp), torch.where(abs(sp) < 1e-10, 0, sp)
    erv, ezv, erh, eph = fields(r, rho, z)
    radial = vertical * erv + sn * cp * erh
    azimuth = sn * sp * eph
    axial = vertical * ezv - sn * cp * erv
    return torch.stack((rx * radial - ry * azimuth, ry * radial + rx * azimuth, axial), dim=-1)


class Sommerfeld:
    """One soil and one frequency for a GN 2 wire plan."""

    def __init__(self, model, profile, device, table):
        self.profile = profile
        self.device = device
        self.soil = model.soil
        self.frequency = model.f
        eps, sigma = self.soil
        if not math.isfinite(model.f) or model.f <= 0:
            raise ValueError("GN 2 requires positive finite frequency")
        if not math.isfinite(eps) or eps <= 0 or not math.isfinite(sigma):
            raise ValueError("unsupported GN 2 soil")
        self.wave = profile.wavelength(model.f)
        self.epsc = complex(eps, sigma if sigma < 0 else -sigma * self.wave * profile.soil_loss)
        self.u = 1 / cmath.sqrt(self.epsc)
        self.frati = (self.epsc - 1) / (self.epsc + 1)
        self.table = self._checked(table) if table is not None else None

    def _checked(self, table):
        if not isinstance(table, GroundTable):
            raise ValueError("GN 2 requires a SOMNEC GroundTable")
        if not matches(table.epsc, self.epsc):
            raise ValueError("SOMNEC ground table does not match the soil and frequency")
        if any(region.device != torch.device(self.device) for region in table.regions):
            return GroundTable(
                table.epsc, tuple(region.to(self.device) for region in table.regions)
            )
        return table

    def check_wavelength(self, wavelength):
        if (
            wavelength.ndim
            or wavelength.requires_grad
            or not math.isclose(wavelength.item(), self.wave, rel_tol=1e-14)
        ):
            raise ValueError("GN 2 needs a separate plan for each fixed frequency")

    def correction(self, d, v, radius, length, constant=None, *, source_integral=None):
        """Return Cartesian corrections for constant, sine and cosine currents.

        d and v are the image-to-observer vector and image direction.
        ROM2 uses the direct minus FRATI-scaled image field before testing
        as its error scale. A supplied integration rule receives individual
        shifted rays, directions, lengths and the same table sampler.
        """
        if self.table is None:
            self.table = self._checked(generate(*self.soil, self.frequency))
        k = self.profile.two_pi
        if source_integral is None:
            if constant is None:
                raise ValueError("ROM2 needs the constant-current field for its error scale")
            shape = constant.shape[:-1]
        else:
            shape = d.shape[:-1]
        sn, xsn, ysn = _source_axes(v)
        shifted = _shift(d, v, radius, xsn, ysn).expand(*shape, 3).reshape(-1, 3)
        axis = torch.stack((sn, xsn, ysn, -v[..., 2]), dim=-1).expand(*shape, 4).reshape(-1, 4)
        r2 = (d * d).sum(-1).expand(shape).reshape(-1)
        zp = (d * v).sum(-1).expand(shape).reshape(-1)
        v = v.expand(*shape, 3).reshape(-1, 3)
        length = length.expand(shape).reshape(-1)
        radius = radius.expand(shape).reshape(-1)
        size = (r2.numel(), 3, 3)
        result = (
            constant.new_empty(size)
            if source_integral is None
            else d.new_empty(size, dtype=torch.complex128)
        )

        # EFLD tests squared distance before moving the observation point.
        within_table = r2 <= 0.95
        (near,) = torch.where(within_table)
        if near.numel():

            def field(r, rho, z):
                theta = torch.where(rho < 1e-12, 1.570796327, torch.atan2(z, rho))
                factor = torch.exp(-1j * k * r) / r
                return tuple(factor * q for q in interpolate(self.table, r, theta))

            def sample(i, t):
                j = near[i]
                ray = shifted[j] - t[:, None] * v[j]
                vec = _cartesian(ray, axis[j], field)
                kt = k * t
                return torch.stack(
                    (vec, torch.sin(kt)[:, None] * vec, torch.cos(kt)[:, None] * vec), dim=1
                )

            if source_integral is None:
                dmin = 0.01 * torch.linalg.vector_norm(constant.reshape(-1, 3)[near], dim=-1)
                integrated = _romberg(length[near], dmin, sample, self.profile)
            else:
                integrated = source_integral(shifted[near], v[near], length[near], sample)
            # Near the image axis EFLD reduces the transverse field.
            rh = r2[near] - zp[near] ** 2
            off = rh > 1e-10
            safe = torch.where(off, rh, 1.0)
            dm = torch.where(off, torch.sqrt(safe / (safe + radius[near] ** 2)), 0.0)
            dm = torch.where(dm > 0.95, 1.0, dm)
            unit = v[near, None, :]
            axial = (integrated * unit).sum(-1, keepdim=True) * unit
            result[near] = dm[:, None, None] * integrated + (1 - dm)[:, None, None] * axial

        (far,) = torch.where(~within_table)
        if far.numel():

            def norton(r, rho, z):
                return _norton(r, rho, z, k, self.u, self.frati)

            vec = _cartesian(shifted[far], axis[far], norton)
            value = vec * length[far, None]
            phase = self.profile.pi * length[far, None]
            result[far] = torch.stack((value, 0 * value, value * torch.sin(phase) / phase), dim=1)
        return result.reshape(*shape, 3, 3)
