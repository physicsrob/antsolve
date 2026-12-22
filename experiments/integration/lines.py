"""Compare reductions of nearby segment pairs on identical receiver panels.

All reductions retain the point charges. The 'edges' variant evaluates both
pairs of edges analytically before integrating the area term. See lines.md.
"""

from math import pi

import torch

from antsolve.solvers.integrals.edges import (
    _points,
    basis,
    edges,
    projection,
    weak_fields,
)
from antsolve.solvers.integrals.moments import difference, source_moments


def _regular(x, p, r, radial, c, H, J):
    """Traveling-wave residual after extracting the static source moment."""
    sn, co = p.sin(), p.cos()

    def wave(q):
        y = (r - q * x) / 2
        # exp(-iy) sinc(y) continues (exp(-2iy)-1)/(-2iy) through y=0.
        edge = (radial + q * c[:, None]) * torch.exp(-1j * y) * torch.sinc(y / pi)
        return (co + 1j * q * sn) * difference(edge)

    plus, minus = wave(1), wave(-1)
    static = c * H
    field = torch.stack(
        (c * J, sn * static - (plus - minus) / (2j), co * static - c * J - (plus + minus) / 2), -1
    )
    log_term = H[:, None] * torch.stack((torch.zeros_like(p), co, -sn), -1)
    return field, log_term


def _source_first(x, r, t, ell, c, J, green):
    """Elementary source endpoints apart from the derivative of the tip field."""
    a = (c[:, None] + ell[:, None] * x) * green
    b = 1j * ell[:, None] * r * green
    sn, co = t.sin(), t.cos()
    sine = -difference(a * co + b * sn)
    cosine = difference(a * sn - b * co)
    return torch.stack((c * J, sine, cosine - c * J), -1)


def _fields(ids, d, u, v, T, radius, form, analytic):
    if form == "weak":
        return weak_fields(ids, d, u, v, T, radius, analytic)
    t, x, perp, p, b2, r, green, H, c = projection(ids, d, u, v, T, radius)
    moments = source_moments(x, p, b2, r, H, green, harmonics=False, analytic=analytic)
    g = basis(t)
    trace = difference(green[:, :, None] * g)
    radial = (d * u[ids, None, :]).sum(-1) / r
    if form == "regular":
        field, log_term = _regular(x, p, r, radial, c, H, moments)
        trace = trace - log_term
    else:
        ell = (perp * u[ids]).sum(-1) / b2
        field = _source_first(x, r, t, ell, c, moments, green)
        if form == "source":
            gs = -(1 + 1j * r) * green * radial / r
            field = field - difference(gs[..., None] * g)
            trace = None
    return field, trace


def line(delta, u, v, S, T, radius, *, order=14, form="regular", analytic=True, swap=True):
    """Use this as the near rule in pairs.integrate. All lengths in radians.

    The edges option evaluates every edge of the weak form analytically.
    Set analytic=False to differentiate the finite series with PyTorch.
    """
    if form not in ("weak", "source", "corners", "regular", "edges"):
        raise ValueError(f"unknown form {form!r}")
    if form == "edges":
        return edges(delta, u, v, S, T, radius, order=order, analytic=analytic, swap=swap)
    # Integrate the shorter interval numerically. Keep the original radius.
    reverse = (S.detach() > T.detach()) & swap
    delta = torch.where(reverse[:, None], -delta, delta)
    u, v = torch.where(reverse[:, None], v, u), torch.where(reverse[:, None], u, v)
    S, T = torch.where(reverse, T, S), torch.where(reverse, S, T)
    ids, s, ds, signs, d = _points(delta, u, v, S, T, radius, order)

    field, trace = _fields(ids, d, u, v, T, radius, form, analytic)
    f = basis(s)
    raw = (f * ds[:, None])[..., None] * field[:, None, :]
    if trace is not None:
        df = torch.stack((torch.zeros_like(s), s.cos(), -s.sin()), -1)
        tested = df * ds[:, None] - f * signs[:, None]
        raw = raw + tested[..., None] * trace[:, None, :]
    # Accumulate the other edge and area terms before adding the large
    # point charges at the last two nodes. This matters on short wires.
    initial = raw.new_zeros(len(S), 3, 3)
    value = initial.index_add(0, ids, raw)
    return torch.where(reverse[:, None, None], value.mT, value)
