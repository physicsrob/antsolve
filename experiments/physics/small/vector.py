"""Cycle testing in the small-argument regime of the Antsolve wire kernel."""

from math import comb, factorial

import torch

from antsolve.solvers.integrals import cylinder, edges, pairs
from antsolve.solvers.integrals.moments import difference
from antsolve.solvers.integrals.source import SCALE
from antsolve.solvers.sinusoidal import K


def _moments(x, p, b2, r, H):
    """Real vector moments for the three local basis functions.

    Avoid subtracting nearly equal cosine and constant moments. In radians
    x = t - p, r² = x² + b². Start from integrals of x^n / r, and integrate
    both cos(r) and the basis through total degree eight.
    """
    power = [H, difference(r)]
    for n in range(2, 9):
        edge = difference(x ** (n - 1) * r)
        power.append((edge - (n - 1) * b2 * power[n - 2]) / n)
    # Shift to t before expanding radial powers, keeping total degree.
    power = [sum(comb(n, j) * p ** (n - j) * power[j] for j in range(n + 1)) for n in range(9)]
    weighted = power.copy()
    for m in range(1, 5):
        power = [
            w - 2 * p * v + (p.square() + b2) * u for u, v, w in zip(power, power[1:], power[2:])
        ]
        for n, moment in enumerate(power):
            weighted[n] = weighted[n] + (-1) ** m / factorial(2 * m) * moment

    def term(n):
        return (-1) ** (n // 2) / factorial(n) * weighted[n]

    return torch.stack(
        (weighted[0], sum(map(term, range(1, 9, 2))), sum(map(term, range(2, 9, 2)))), -1
    )


def _near(delta, u, v, S, T, radius):
    """Same short-side choice, receiver panels and line moments as edges."""
    swap = S.detach() > T.detach()
    delta = torch.where(swap[:, None], -delta, delta)
    u, v = torch.where(swap[:, None], v, u), torch.where(swap[:, None], u, v)
    S, T = torch.where(swap, T, S), torch.where(swap, S, T)
    ids, s, ds, _, d = edges._points(delta, u, v, S, T, radius, 12)
    _, x, _, p, b2, r, _, H, dot = edges.projection(ids, d, u, v, T, radius)
    field = _moments(x, p, b2, r, H)
    tests = edges.basis(s) * (ds * dot)[:, None]
    value = S.new_zeros((len(S), 3, 3)).index_add(0, ids, tests[..., None] * field[:, None])
    return torch.where(swap[:, None, None], value.mT, value)


def _direct(*args, order):
    left, right, dot, r2, _ = pairs._grid(*args, order)
    r = r2.sqrt()
    return left.mT @ (dot * r.cos() / r) @ right


def _vector(*args):
    """Short-pair quadrature, with no point charges or scalar derivative."""
    delta, u, v, S, T, radius = (a.detach() for a in args)
    distance = (delta.square().sum(-1) + radius.square()).sqrt()
    larger, smaller = torch.maximum(S, T), torch.minimum(S, T)
    if larger.max() >= 0.01 or (distance + S + T).max() > 0.1:
        raise ValueError("study needs half lengths < 0.01 and pair extents <= 0.1 rad")
    remaining = torch.ones_like(S, dtype=torch.bool)
    parts, indices = [], []
    for order, limit, _ in pairs._RULES:
        smooth = remaining & (larger <= (distance - smaller) * limit)
        for i in smooth.nonzero().flatten().split(65536 // order**2):
            if len(i):
                indices.append(i)
                parts.append(_direct(*(q[i] for q in args), order=order))
        remaining &= ~smooth
    for i in remaining.nonzero().flatten().split(128):
        if len(i):
            indices.append(i)
            parts.append(_near(*(q[i] for q in args)))
    reactive = torch.cat(parts)[torch.cat(indices).argsort()]

    # In the regular (radiating) part use Antsolve's degree-eight cutoff
    # and four-point grid. The omitted constant integrates to zero against
    # a closed test or source. This is ONLY for blocks touching a cycle.
    radiation = []
    for i in torch.arange(len(S)).split(2048):
        left, right, dot, x, _ = pairs._grid(*(q[i] for q in args), 4)
        sinc1 = x * (-1 / 6 + x * (1 / 120 + x * (-1 / 5040 + x / 362880)))
        radiation.append(left.mT @ (dot * sinc1) @ right)
    return torch.complex(reactive, -torch.cat(radiation))


def circulation_rows(g, cycles):
    """Local cycle rows against all three source basis functions, in ohms."""
    n = len(g.length)
    i, j = torch.triu_indices(n, n)
    active = cycles.ne(0).any(1)
    keep = active[i] | active[j]
    i, j = i[keep], j[keep]
    h = K * g.length / 2
    args = K * (g.center[i] - g.center[j]), g.direction[i], g.direction[j], h[i], h[j]
    blocks = _vector(*args, K * g.radius[i])
    other = torch.where(g.radius[i] != g.radius[j])[0]
    if len(other):
        reverse = _vector(*(q[other] for q in args), K * g.radius[j[other]])
        blocks = blocks.index_copy(0, other, (blocks[other] + reverse) / 2)
    local = blocks.new_zeros((n, n, 3))
    local[i, j] = SCALE * blocks[:, 0]
    local[j, i] = SCALE * blocks[:, :, 0]

    # Cylinder acts on the continuous densities. Its constant-test row
    # already has no charge term. No junction here has a radius step.
    a, b, delta = cylinder.correction(g, i, j)
    if delta is not None:
        local[a, b] += delta[:, 0]
        take = a != b
        local[b[take], a[take]] += delta[take, :, 0]
    return cycles.mT @ local.flatten(1)
