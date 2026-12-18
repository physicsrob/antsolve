"""Independent direct radiation integral over the swept sheet, and cut currents."""

from math import pi

import numpy as np

ETA = 376.73


def modes(angle, m):
    t = angle[..., None] * np.arange(1, m + 1)
    basis = np.ones((*angle.shape, 2 * m + 1))
    basis[..., 1::2], basis[..., 2::2] = np.cos(t), np.sin(t)
    return basis


def _sample(sol, i, u):
    v = sol.axial[i, 0] * (1 - u[..., None]) + sol.axial[i, 1] * u[..., None]
    v[..., 0] += 4 * u * (1 - u) * sol.bubble[i]
    return v


def turn(sol, index=0):
    """Coefficients at mid-arc, plus inside and outside axial values (A)."""
    tube = sol.tube
    curved = np.unique(tube.section[np.any(tube.curvature != 0, axis=1)])
    part = np.flatnonzero(tube.section == curved[index])
    i = part[len(part) // 2]
    coeff = _sample(sol, i, np.array(0.5 if len(part) % 2 else 0.0))
    angle = np.arctan2(*tube.curvature[i, ::-1])
    ends = modes(angle + np.array([0.0, pi]), len(coeff) // 2) @ coeff
    return coeff, ends


def elements(sol, order=7, around=None):
    """Cartesian source locations and J dS in A m, including both current components."""
    t = sol.tube
    m = sol.axial.shape[-1] // 2
    if around is None:
        around = m + 10
    if around <= m + 1:
        raise ValueError("underresolved angular quadrature")
    x, w = np.polynomial.legendre.leggauss(order)
    i = np.arange(t.n)[:, None]
    u = (x[None, :] + 1) / 2
    pos, tangent, e, f = t.frame(i, u)
    phi = 2 * pi * np.arange(around) / around
    cs, sn = np.cos(phi), np.sin(phi)
    radial = e[:, :, None, :] * cs[:, None] + f[:, :, None, :] * sn[:, None]
    point = pos[:, :, None, :] + t.a * radial
    basis = modes(phi, m)
    current = _sample(sol, i, u) @ basis.T
    hoop = sol.hoop @ basis.T
    h = 1 - t.a * (t.curvature @ np.stack((cs, sn)))
    axial = tangent[:, :, None, :] * (h[:, None, :] * current)[..., None]
    azimuth = f[:, :, None, :] * cs[:, None] - e[:, :, None, :] * sn[:, None]
    weight = (t.length[:, None] * w) / (2 * around)
    j = (axial + t.a * azimuth * hoop[:, None, :, None]) * weight[:, :, None, None]
    return point.reshape(-1, 3), j.reshape(-1, 3)


def sphere(order):
    z, w = np.polynomial.legendre.leggauss(order)
    theta, phi = np.meshgrid(np.arccos(z), pi * np.arange(2 * order) / order, indexing="ij")
    return theta.ravel(), phi.ravel(), np.repeat(pi * w / order, 2 * order)


def field(k, sources, theta, phi):
    """Return both transverse r exp(+ikr) E phasors for paired angles in radians."""
    pos, j = sources
    theta, phi = np.broadcast_arrays(theta, phi)
    shape = theta.shape
    st, ct = np.sin(theta.ravel()), np.cos(theta.ravel())
    sp, cp = np.sin(phi.ravel()), np.cos(phi.ravel())
    n = np.stack((st * cp, st * sp, ct), axis=1)
    pol = np.stack(
        [np.stack((ct * cp, ct * sp, -st), axis=1), np.stack((-sp, cp, np.zeros_like(sp)), axis=1)],
        axis=1,
    )
    out = np.empty((len(n), 2), complex)
    step = max(1, 524288 // len(pos))
    for start in range(0, len(n), step):
        ix = slice(start, start + step)
        phase = k * (n[ix] @ pos.T)
        moment = np.exp(1j * phase) @ j
        out[ix] = np.einsum("ij,ikj->ik", moment, pol[ix])
    return out.reshape(*shape, 2) * (-1j * ETA * k / (4 * pi))


def norm2(values, weight):
    return np.sum(abs(values) ** 2, axis=1) @ weight


def measure(sol, *, polar=12, order=7, around=None, phi90=pi / 2):
    sources = elements(sol, order, around)
    theta, phi, weight = sphere(polar)
    values = field(sol.tube.k, sources, np.r_[pi / 2, pi / 4, theta], np.r_[phi90, 0, phi])
    pattern = values[2:]
    rad = norm2(pattern, weight) / (2 * ETA)
    accepted = 0.5 * (1 / sol.z).real
    out = dict(
        r_ohm=sol.z.real,
        x_ohm=sol.z.imag,
        accepted_w=accepted,
        radiated_w=rad,
        defect_pp=100 * (rad / accepted - 1),
    )
    for angle, vec in zip((90, 45), values[:2], strict=True):
        for d, c in zip(("theta", "phi"), vec, strict=True):
            out[f"{d}{angle}_real_v"] = c.real
            out[f"{d}{angle}_imag_v"] = c.imag
        gain = 4 * pi * np.vdot(vec, vec).real / (2 * ETA * accepted)
        out[f"gain{angle}_dbi"] = 10 * np.log10(gain)
    return out, pattern


def compare_patterns(values, ref):
    """Full sphere, unnormalized complex fields including drive amplitude and phase."""
    weight = sphere(12)[2]
    diff = values - ref
    scale = max(np.linalg.norm(ref, axis=1))
    return dict(
        pattern_rel=np.sqrt(norm2(diff, weight) / norm2(ref, weight)),
        peak_rel=max(np.linalg.norm(diff, axis=1)) / scale,
    )
