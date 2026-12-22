"""Outgoing TE/TM admittances of a finite stack, for exp(+j omega t)."""

import numpy as np
import torch


def _root(b2, xp):
    z = xp.sqrt(b2)
    return z.real - 1j * abs(z.imag)


def _coefficients(stack, mu, xp):
    """One load transformation for both the spectral integral and sky fields.

    Scale cos(kd*b) and j sin(kd*b)/b by exp(-j kd*b). This common
    factor cancels in the admittance ratio. No growing exponential is
    needed, and the sine quotient has limit j kd at the slab cutoff.
    """
    mu2 = mu * mu
    load = stack.substrate
    ys = _root((load - 1) + mu2, xp)
    yp = ys / load
    # For media very close to air the subtraction mu-y can erase
    # the reflection. Transform that difference directly in this case.
    weak = abs(load - 1) < 0.05 and all(abs(e - 1) < 0.05 for e, _ in stack.layers)
    if weak:
        delta_s = (1 - load) / (mu + ys)
        delta_p = ((load - 1) * mu + delta_s) / load
    # For Cartesian sky fields track (ys*yp - mu²)/(1 - mu²)
    # analytically through each transformation. This keeps both the
    # field and its direction derivative regular at zenith.
    radial = (load - 1) / load
    for eps, kd in reversed(stack.layers):
        b2 = (eps - 1) + mu2
        b = mu if eps == 1 else _root(b2, xp)
        change = xp.expm1((-2j * kd) * b)
        c = 1 + 0.5 * change
        s = xp.where(b == 0, 1j * kd, -0.5 * change / (b + (b == 0)))
        ds, dp = c + s * ys, c + (s * eps) * yp
        if weak:
            # delta' = [(c - mu*a*s)*delta + s*(mu²*a - b²/a)] / d
            # with a=1 for TE and a=eps for TM.
            delta_s = ((c - s * mu) * delta_s - s * (eps - 1)) / ds
            delta_p = ((c - s * mu * eps) * delta_p + s * (eps - 1) * (mu2 + (mu2 - 1) / eps)) / dp
        if xp is torch:
            radial = (
                (c * c - s * s * mu2 * eps) * radial
                + (eps - 1) * s * (c * (ys / eps + yp) + s * (b2 / eps + mu2))
            ) / (ds * dp)
        front_s = (c * ys + s * b2) / ds
        front_p = (c * yp + s * (b2 / eps)) / dp
        if xp is np and eps.imag == 0:
            # Through a lossless slab the normal flux is conserved.
            # Recover Re(y) from that identity to avoid subtracting
            # almost equal terms for opaque, evanescent modes.
            attenuation = np.exp((2 * kd) * b.imag)
            front_s.real = ys.real * attenuation / abs(ds) ** 2
            front_p.real = yp.real * attenuation / abs(dp) ** 2
        ys, yp = front_s, front_p

    if not weak:
        delta_s, delta_p = mu - ys, mu - yp
    rs, rp = delta_s / (mu + ys), delta_p / (mu + yp)
    if xp is torch:
        return rs, rp, 2 * radial / ((mu + ys) * (mu + yp))
    reflection = np.column_stack((rs, rp))
    y = np.column_stack((ys, yp))
    denom = abs(mu[:, None] + y)
    # This is the real flux through the *outer* face, including any
    # dissipation in the layers as well as flux reaching the half-space.
    weight = 4 * (abs(mu[:, None]) / denom) * (y.real / denom)
    return reflection, weight


def fresnel(stack, mu):
    """Air-side amplitudes and flux weights on both integration axes."""
    with np.errstate(all="ignore"):
        reflection, weight = _coefficients(stack, mu, np)
    if not (np.isfinite(reflection).all() and np.isfinite(weight).all()):
        raise ValueError("ground layer Fresnel coefficients outside numerical range")
    if np.any(weight < -128 * np.finfo(float).eps * np.maximum(1, abs(reflection))):
        raise ValueError("failed to resolve passive flux through ground layers")
    return reflection, np.maximum(weight, 0)


def sky(stack, mu):
    """Differentiable TE/TM reflection and radial projector for the sky."""
    return _coefficients(stack, mu.to(torch.complex128), torch)


def resolved(stack, mu, left, right, extrapolate):
    """Check a proposed Gauss panel for rapid phase and narrow resonances.

    A panel chosen from the air-side geometry alone can straddle several
    Fabry-Perot fringes. Bound the round trip phase of each visible slab,
    then test how well the interpolated amplitudes predict both endpoints.
    """
    ends = np.array((left, right), dtype=np.complex128)
    order = len(mu)
    variation = 0.0
    for eps, kd in stack.layers:
        b = _root((eps - 1) + ends * ends, np)
        if (2 * kd) * b.imag.max() < -40:
            break
        variation += (2 * kd) * abs(b[0] - b[1])
    if variation > order:
        return False
    r, _ = fresnel(stack, np.concatenate((mu, ends)))
    error = abs(extrapolate @ r[:-2] - r[-2:])
    scale = np.maximum(1, abs(r).max(axis=0))
    return (error <= 10 ** (-order / 3) * scale).all()
