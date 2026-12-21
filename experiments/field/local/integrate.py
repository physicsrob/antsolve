"""Two independent axial rules and two current-only predictions, all in SI units."""

from functools import lru_cache
from math import pi

import numpy as np

from .modal import _rings, gauss
from .trace import basis


def span(leg, start, length=1.26):
    """Find complete panels spanning the intended physical interval."""
    indices = [np.argmin(abs(leg.cuts - z)) for z in (start, start + length)]
    np.testing.assert_allclose(leg.cuts[indices], [start, start + length], atol=2e-13, rtol=0)
    return np.arange(*indices)


@lru_cache(maxsize=4)
def profile(order=128):
    """Integral of the squared static unit-radius ring response over one half-line."""
    t, w = gauss(order)
    x = t**3 / (1 - t**3)
    jacobian = 3 * t**2 / (1 - t**3) ** 2
    potential = _rings(x, 1.0, 0.0, 0.0, 3, 64, False)
    return (w * jacobian) @ (pi * potential.real) ** 2


def indicators(leg, panels):
    """Angular mean squares of both log amplitudes and of the predicted slope."""
    if leg.m > 2:
        raise ValueError("only the first three profile integrals are tabulated")
    indices = panels[:, None] + np.arange(2)
    log_coeff = leg.log_amplitudes[indices]
    slope = leg.predict_hoop_slope(panels)
    # Real sines and cosines have half the mean square of the constant.
    mode = (np.arange(2 * leg.m + 1) + 1) // 2
    weight = np.where(mode == 0, 1.0, 0.5)
    by_mode = (abs(log_coeff) ** 2).sum(1) * weight
    return by_mode @ np.eye(3)[mode], abs(slope) ** 2 @ weight


def predictions(leg, panels):
    """Panel mean squares from local charge coefficients. No new field evaluation."""
    lengths = leg.lengths[panels]
    jumps, slope = indicators(leg, panels)
    return leg.a / lengths * (jumps @ profile()), lengths**2 / 12 * slope


def unresolved(field, phi, m):
    """Squared residual after projecting out all represented angular orders."""
    f = basis(phi, m)
    if len(phi) <= 2 * m + 1:
        raise ValueError("no independent samples for the missing harmonics")
    projection = f @ (f / np.sum(f**2, axis=0)).T
    return (abs(field - projection @ field) ** 2).mean(axis=1)


def missing_orders(trace, panels, *, samples=1, angles=12):
    """Only the remote bodies and bends contribute beyond the leg's angular order."""
    t, w = gauss(samples)
    leg = trace.leg
    z = leg.cuts[panels, None] + leg.lengths[panels, None] * t
    phi = np.arange(angles) * (2 * pi / angles)
    field = trace.off_leg(z.ravel(), phi)
    residual = unresolved(field, phi, leg.m).reshape(len(panels), samples, 2)
    return (residual * w[None, :, None]).sum(1)


def _rule(a, half, n, subtract):
    """Distances from each cut and dimensional weights on one half-panel."""
    t, w = gauss(n)
    if subtract:
        # A core, logarithmic shoulder and linear outer intervals. Limit
        # each outer interval to three times the 50 mm support clearance.
        inner = 32 * a
        if np.any(half <= inner):
            raise ValueError("the composite rule requires these long straight panels")
        u = np.log(inner / a)
        count = max(1, int(np.ceil(np.max((half - inner) / 0.15))))
        direct = (np.arange(count)[:, None] + t).ravel() / count
        outer_w = np.tile(w, count) / count
        core = a * t * t * np.ones_like(half)
        tail = a * np.exp(t * u) * np.ones_like(half)
        outer = inner + (half - inner) * direct
        distance = np.hstack((core, tail, outer))
        weights = np.hstack(
            (2 * w * a * t * np.ones_like(half), w * u * tail, outer_w * (half - inner))
        )
    else:
        # Independent, direct integration on the full half-panel.
        distance = half * t**3
        weights = w * 3 * t * t * half
    return distance, weights


def _core(trace, cuts, phi, distance, weights, **opts):
    """Analytic integral minus sampled integral of |A log(8a/x) + B|²."""
    leg = trace.leg
    seam = np.unique(cuts)
    finite = trace.evaluate(leg.cuts[seam], phi, finite_part=True, **opts)[..., 0]
    const = finite[np.searchsorted(seam, cuts)]
    amp = leg.log_amplitudes[cuts] @ basis(phi, leg.m).T
    # The mean and variance of log(a/x) over x in (0,a) both equal one.
    integrated = leg.a * (abs(amp) ** 2 + abs(const + (1 + np.log(8)) * amp) ** 2).mean(-1)
    core = np.log(8 * leg.a / distance[:, None, :, None])
    sample = abs(const[:, :, None, :] + amp[:, :, None, :] * core) ** 2
    quadrature = (weights[:, None, :] * sample.mean(-1)).sum(-1)
    return (integrated - quadrature).sum(1)


def measure(trace, panels, *, n=12, angles=6, phase=0.0, subtract=True, **opts):
    """Return panel-average squared traces, axial core and hoop prediction error."""
    leg = trace.leg
    length = leg.lengths[panels]
    if np.any(length <= 2 * leg.a):
        raise ValueError("these rules assume panels longer than a diameter")
    cuts = panels[:, None] + np.arange(2)
    half = length[:, None] / 2
    distance, weights = _rule(leg.a, half, n, subtract)
    side = np.array([1, -1])[None, :, None]
    z = leg.cuts[cuts][:, :, None] + side * distance[:, None, :]
    phi = np.arange(angles) * 2 * pi / angles + phase
    field = trace.evaluate(z.ravel(), phi, **opts).reshape(*z.shape, angles, 2)

    slope = leg.predict_hoop_slope(panels) @ basis(phi, leg.m).T
    d = side * (distance - half)[:, None, :]
    error = field[..., 1] - slope[:, None, None, :] * d[..., None]
    squared = (abs(field) ** 2).mean(-2)
    estimates = (squared * weights[:, None, :, None]).sum(axis=(1, 2))
    mismatch = ((abs(error) ** 2).mean(-1) * weights[:, None, :]).sum(axis=(1, 2))
    core = None
    if subtract:
        correction = _core(trace, cuts, phi, distance[:, :n], weights[:, :n], **opts)
        estimates[:, 0] += correction
        core = (squared[:, :, :n, 0] * weights[:, None, :n]).sum(axis=(1, 2))
        core = (core + correction) / length
    return estimates[:, 0] / length, estimates[:, 1] / length, core, mismatch / length
