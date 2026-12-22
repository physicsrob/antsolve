"""Radiation and downward flux above planar ground.

Peak phasors use exp(+j omega t). The electric field in the upper half
space is the coherent sum of direct and reflected radiation. Waves that
decay exponentially in air can still carry real power into the ground.
"""

from math import pi

import numpy as np
import torch

from . import _equivalent, _layer_modes, _spectrum, fields, gradients
from .layers import _Stack
from .types import ETA, Currents


def _upper(n):
    if (n[..., 2] < 0).any():
        raise ValueError("ground calculations require directions in the upper hemisphere")


def _mirror(n):
    return torch.cat((n[..., :2], -n[..., 2:]), dim=-1)


def _reflected(n, electric, eps):
    """Cartesian form of the TE/TM Fresnel dyad, regular even at zenith.

    Horizontally the two eigenvalues are r_s (azimuthal) and -r_p
    (radial). In the radial projector replace -(r_s+r_p)/(1-mu²)
    by its analytic simplification. This also preserves the directional
    derivative where the azimuth is undefined.
    """
    if eps is None:
        return -_mirror(electric)
    if eps == 1:
        return electric * 0
    h, mu = n[..., :2], n[..., 2:]
    if isinstance(eps, _Stack):
        rs, rp, c = _layer_modes.sky(eps, mu)
    else:
        v = torch.sqrt((eps - 1) + mu.square().to(torch.complex128))
        if _spectrum._weak_contrast(eps):
            difference = (1 - eps) / (mu + v)
            rs = difference / (mu + v)
            rp = ((eps - 1) * mu + difference) / (eps * mu + v)
        else:
            rs = (mu - v) / (mu + v)
            rp = (mu - v / eps) / (mu + v / eps)
        c = (2 * ((eps - 1) / eps) / (mu + v)) / (mu + v / eps)
    horizontal = electric[..., :2]
    radial = (h * horizontal).sum(-1, keepdim=True)
    return torch.cat((rs * horizontal + c * radial * h, rp * electric[..., 2:]), dim=-1)


def reflect(direction, polarization, eps):
    """Arrival direction and transverse field of the reflected incident wave."""
    n, e = fields.wave(direction, polarization)
    _upper(n)
    m = _mirror(n)
    reflected = _reflected(n, e, _spectrum.permittivity(eps))
    # Near a Brewster null, the longitudinal rounding error can exceed
    # the surviving transverse field. Restore transversality before the
    # reflected wave is passed to another relative polarization check.
    reflected = reflected - m * ((m * reflected).sum() / m.square().sum())
    return m, reflected


def far(currents, k, eps, directions):
    """Outgoing Cartesian r exp(+jkr) E in V, for upper-hemisphere directions."""
    n = fields._vector(directions, "directions", batch=True, unit=True)
    _upper(n)
    eps = _spectrum.permittivity(eps)
    if eps == 1:
        return fields.far(currents, k, n)
    rays = torch.cat((n, _mirror(n)))
    direct, down = fields.far(currents, k, rays).chunk(2)
    return direct + _reflected(n, down, eps)


def _relative(currents):
    """A shared horizontal phase cancels from power, even in the evanescent band."""
    if not currents:
        raise ValueError("ground power requires at least one body")
    shifts = [fields._vector(c.shift, "shift") for c in currents]
    origin = torch.cat((shifts[0][:2], shifts[0].new_zeros(1)))
    return tuple(
        Currents(c.surface, s - origin, c.j, c.m) for c, s in zip(currents, shifts, strict=True)
    )


def _radiation(currents, k, eps, order, *, sky_only):
    bodies = tuple(c.surface for c in currents)
    shifts = np.array([[x.item() for x in c.shift] for c in currents])
    # The spectrum caps the propagating grid. Share one geometry sampling
    # across all directions. fields.far streams its Fourier phase tables.
    n, w = [], []
    # Preflight the full requested spectrum before starting the field work.
    for batch in _spectrum.batches(bodies, k, eps, shifts, order, propagating_only=sky_only):
        if batch.evanescent:
            break
        n.append(np.column_stack((batch.u[:, None] * batch.d, batch.mu.real)))
        w.append(batch.weights)
    field = far(currents, k, eps, np.concatenate(n))
    intensity = field.abs().square().sum(-1)
    power = torch.from_numpy(np.concatenate(w)) @ intensity * (pi / ETA)
    if not torch.isfinite(power):
        raise ArithmeticError("nonfinite radiated power")
    return power


def radiated(currents, k, eps, order):
    """Outgoing watts in the upper hemisphere from the coherent Cartesian field."""
    return _radiation(_relative(currents), fields._wave_number(k), eps, order, sky_only=True)


def _transmitted(bodies, magnetic, k, eps, order, packed, derivative):
    """Integrate the two transmitted powers or their real Jacobian in batches."""
    from ._ground_modes import transform

    size = 3 * len(bodies)
    shifts = packed[:size].reshape(-1, 3)
    start = size + size % 2
    j = packed[start:].view(np.complex128)
    counts = [b.n * (2 if m else 1) for b, m in zip(bodies, magnetic, strict=True)]
    offsets = np.cumsum([0, *counts])
    slices = [slice(a, b) for a, b in zip(offsets[:-1], offsets[1:], strict=True)]
    result = np.zeros((2, len(packed)) if derivative else 2)
    if derivative:
        positions = result[:, :size].reshape(2, len(bodies), 3)
        currents = result[:, start:].view(np.complex128)
    for batch in _spectrum.batches(bodies, k, eps, shifts, order):
        _, transmission = _spectrum.fresnel(eps, batch.mu)
        channel = int(batch.evanescent)
        field = np.zeros_like(transmission, dtype=np.complex128)
        terms = []
        for body, m, shift, sl in zip(bodies, magnetic, shifts, slices, strict=True):
            matrix = transform(body, k, shift, batch, order)
            if m:
                matrix = _equivalent.downward(matrix)
            wave = matrix @ j[sl]
            field += wave
            if derivative:
                terms.append((matrix, wave))
        # weights include dphi/(2 pi). The spectrum supplies the actual
        # transmitted power factors even below the propagating cutoff.
        weighted = field.conj() * (batch.weights[:, None] * transmission)
        if not derivative:
            result[channel] += (weighted * field).real.sum()
            continue
        # d|F|² = 2 Re(F* dF). A translation changes each body's entire
        # downward transform by the same phase per plane wave.
        phase = (1j * k) * np.column_stack((batch.u[:, None] * batch.d, -batch.mu))
        for i, ((matrix, wave), sl) in enumerate(zip(terms, slices, strict=True)):
            currents[channel, sl] += 2 * np.einsum("np,npk->k", weighted, matrix).conj()
            positions[channel, i] += 2 * ((weighted * wave).sum(1) @ phase).real
    result *= ETA * k**2 / (16 * pi)
    if not np.isfinite(result).all():
        raise ArithmeticError("nonfinite transmitted power or derivative")
    return torch.from_numpy(result)


class _Transmission(gradients._Operator):
    """Recompute a small two-row Jacobian, retaining no spectrum in the AD graph."""

    @staticmethod
    def forward(evaluate, value):
        return evaluate(value, False)

    @staticmethod
    def setup_context(ctx, inputs, output):
        ctx.evaluate, value = inputs
        ctx.save_for_backward(value)
        ctx.save_for_forward(value)

    @staticmethod
    def backward(ctx, seed):
        (value,) = ctx.saved_tensors
        return None, seed @ gradients._Partial.apply(ctx.evaluate, value)

    @staticmethod
    def jvp(ctx, _, tangent):
        (value,) = ctx.saved_tensors
        return gradients._Partial.apply(ctx.evaluate, value) @ tangent


def powers(currents, k, eps, order):
    """Sky, propagating transmission and evanescent transmission in watts."""
    k = fields._wave_number(k)
    eps = _spectrum.permittivity(eps)
    currents = _relative(currents)
    sky = _radiation(currents, k, eps, order, sky_only=eps is None)
    if eps is None:
        return sky, 0 * sky, 0 * sky
    bodies = tuple(c.surface for c in currents)
    shifts = [c.shift for c in currents]
    magnetic = tuple(c.m is not None for c in currents)
    coefficients = torch.cat([v for c in currents for v in fields._coefficients(c, c.surface.n)])
    # The backward of view_as_real reinterprets the packed gradient as
    # complex. Both the offset and the stride between Jacobian rows must
    # be even, including for an odd number of three-coordinate shifts.
    padding = shifts[0].new_zeros(len(shifts) % 2)
    packed = torch.cat([*shifts, padding, torch.view_as_real(coefficients).reshape(-1)])

    def evaluate(value, derivative):
        return _transmitted(bodies, magnetic, k, eps, order, value.numpy(force=True), derivative)

    prop, evan = _Transmission.apply(evaluate, packed).unbind()
    return sky, prop, evan
