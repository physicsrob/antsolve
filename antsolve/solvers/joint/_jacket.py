"""Polarization of electrically thin dielectric jackets on continuous tubes.

Eliminate all coatings together. The common surface solver sees a
projected electric current containing both metal current and the leading
polarization moments. Only the physical metal current flows through a
terminal or dissipates power in copper.
"""

from dataclasses import dataclass, replace
from math import isfinite, pi

import numpy as np
import torch

from ..axial import Jacket
from . import _coverage, _polarization, _sheets, round
from .assembly import live
from .types import ETA, _shape, _tensor


def _layer(tube, k, value):
    if value is None:
        return None
    if not isinstance(tube, round.RoundTube):
        raise ValueError("a jacket requires a RoundTube")
    if not isinstance(value, Jacket):
        raise TypeError("give a Jacket or None for each metal body")
    if _shape(value.outer_radius, "outer_radius") or _shape(value.epsilon_r, "jacket epsilon_r"):
        raise ValueError("jacket outer_radius and epsilon_r must be scalars")
    radius = _tensor(value.outer_radius, "jacket outer_radius", real=True)
    epsilon = _tensor(value.epsilon_r, "jacket epsilon_r")
    b = radius.item()
    if not isfinite(b) or b <= tube.a:
        raise ValueError("jacket outer radius must be finite and larger than the metal radius")
    # Opposing sheets cancel almost completely as b approaches a.
    # Below this resolution even the sign of dissipation can be lost.
    if b < 1.0001 * tube.a:
        raise ValueError("unresolved jacket thickness. Use b/a >= 1.0001 or omit the jacket")
    if not torch.isfinite(epsilon) or epsilon.real < 1 or epsilon.imag > 0:
        raise ValueError("jacket epsilon_r requires finite real part >= 1 and imaginary part <= 0")
    layer = _coverage.layer(tube, value, radius, epsilon)
    # The larger electrical size was checked for full, bonded jackets
    # with moderate permittivity and radius ratio.
    magnitude = abs(epsilon.item())
    limit = 0.09 if isinstance(layer, Jacket) and b <= 6 * tube.a and magnitude <= 3 else 0.05
    if not k * b * magnitude**0.5 <= limit:
        raise ValueError(
            f"electrically thin jacket requires k * outer_radius * sqrt(|εr|) <= {limit}"
        )
    return layer


def layers(metals, k, value):
    """Parse coatings in the same order as conductivities."""
    if value is None:
        return (None,) * len(metals)
    values = value if isinstance(value, (tuple, list)) else (value,)
    if len(values) != len(metals):
        raise ValueError("give one Jacket or None per metal body")
    return tuple(_layer(tube, k, spec) for tube, spec in zip(metals, values, strict=True))


def differentiable(layers):
    return any(live((s.outer_radius, s.epsilon_r)) for s in layers if s is not None)


def workspace(metals, layers, shifts, order, matrix_limit, *, columns, pec=False):
    """Reserve dense charge, current projection and polarization storage."""
    if not any(layers):
        return 0
    n = sum(s.n for s in metals)
    w, coated, sheets, tables = 0, 0, 0, 0
    bare = bare_width = source_width = 0
    for tube, layer in zip(metals, layers, strict=True):
        if layer is None:
            width = _sheets.count(tube)
            bare += width
            bare_width = max(bare_width, width)
            continue
        if isinstance(layer, _coverage.Coverage):
            q, size, rows, rims, storage = _coverage.workspace(tube, layer, order, matrix_limit)
        else:
            q, size = _polarization.sizes(tube)
            rims = _polarization.rim_size(tube)
            rows = 2 * q + rims
            storage = _polarization.workspace(tube, layer.outer_radius, order, matrix_limit)
        source_width = max(source_width, q, rims)
        w += size
        coated += q
        sheets += rows
        tables += storage
    d = bare + coated
    moving = (pec or len(metals) > 1) and live(shifts[: len(metals)])
    track = moving or differentiable(layers)
    cross = 8 * sheets * (bare + sheets)
    # The full response and the metal reaction concatenate the operator
    # and applied-drive columns, including uncoated metal bodies.
    largest = max(8 * sheets**2, 16 * w**2, 16 * d**2, 16 * max(w, n) * (n + columns))
    image = 0
    if pec:
        # Combine image components with direct rows before concatenation.
        # A separated pair has three displacement and two radius partials.
        geometry = moving or any(live(s.outer_radius) for s in layers if s is not None)
        target_width = max(source_width, bare_width)
        pair = 8 * source_width * target_width
        image = cross + pair * (6 if geometry else 2)
        if geometry:
            largest = max(largest, 5 * pair)
    if matrix_limit is not None and largest > matrix_limit:
        raise ValueError(
            f"jacket matrix needs {largest} bytes, exceeding max_matrix_bytes={matrix_limit}"
        )
    work = 16 * (6 * w**2 + 5 * w * d + 5 * w * n + (d + n) ** 2)
    source = 16 * (6 * w + 3 * n) * columns
    return tables + image + cross * (3 if track else 1) + work * (2 if track else 1) + 2 * source


def _inductance(tube, outer, inner=None):
    """Near-field correction for projected axial polarization currents.

    The angular mean of the axial vector potential drops by log(r/a)/(2π)
    from a to r for a locally uniform wire current. Average that difference
    with dη, the normalized uniform flux over a cross section. For the first
    harmonic use the decay a/r together with the r/a moment used in the
    projection. Keep the leading long-cylinder term for each.
    """
    p, n = 2 * tube.m + 1, tube.panels
    # With an air layer the flux is confined to inner <= r <= outer.
    # The conductor field and projected moments still refer to tube.a.
    inner = tube.a if inner is None else inner
    d = outer / inner
    log = torch.log(d)
    mean = (np.log(inner / tube.a) + log / -torch.expm1(-2 * log) - 0.5) / (2 * pi)
    first = (1 - 3 * (tube.a / inner) ** 2 / (1 + d + d**2)) / (8 * pi)
    # Assemble the exact mass of the two endpoint hats and 4t(1-t).
    mass = np.array([[1 / 3, 1 / 6, 1 / 3], [1 / 6, 1 / 3, 1 / 3], [1 / 3, 1 / 3, 8 / 15]])
    ids = np.column_stack(((tube.joint - 1) * p, tube.n - n + np.arange(n)))

    def matrix(columns):
        out = np.zeros((tube.n, tube.n))
        for j in columns:
            count = 2 if j else 3
            pos = ids[:, :count] + j
            row, col = np.broadcast_arrays(pos[:, :, None], pos[:, None, :])
            values = tube.length[:, None, None] * mass[:count, :count]
            keep = (row >= 0) & (col >= 0)
            np.add.at(out, (row[keep], col[keep]), values[keep])
        return torch.from_numpy(out)

    result = mean * matrix((0,))
    return result + first * matrix((1, 2)) if tube.m else result


def _radial(tube, outer, k, sides):
    """Local vector reaction of the mean radial polarization current.

    A uniform radial flux has zero projected current but nonzero magnetic
    energy. Integrating cos(phi)/(4πR) over an infinite cylinder and
    averaging over phi gives min(r,s)/(4π max(r,s)). Use the leading
    radial profile (1-η)u+ηv fixed by the two traces. For s < r its
    integral against s/r is (r²-a²)/(2r) times (1-η/2, η/2).
    """
    a = tube.a
    log = torch.log1p((outer - a) / a)
    x, weights = np.polynomial.legendre.leggauss(24)
    eta = torch.expm1(log * torch.from_numpy(1 + x)) / torch.expm1(2 * log)
    area = (outer - a) * (outer + a)
    weight = torch.from_numpy(weights) * (area * log * k**2 / (16 * pi)) * eta
    left = torch.stack((1 - eta, eta))
    right = torch.stack((1 - eta / 2, eta / 2))
    gram = (left * weight) @ right.T
    gram = gram + gram.T

    # The slope basis 1-2t has one third of the constant's squared norm.
    d = (2 * tube.m + 2) * tube.panels
    traces = sides[: 2 * d].reshape(2, tube.panels, -1, sides.shape[1])[:, :, [0, -1]]
    flux = torch.stack((-traces[0], traces[1]))
    mass = torch.from_numpy(tube.length[:, None] * np.array([1.0, 1 / 3]))
    reaction = (gram @ flux.flatten(1)).reshape_as(flux) * mass[..., None]
    return flux.flatten(0, 2).T @ reaction.flatten(0, 2)


def _blocks(metals, k, layers, shifts, order, mutual_order, cache, resistance, *, pec=False):
    """Form the field, coupling and projected-current blocks before elimination.

    With P the physical polarization current density divided by k and H
    the equivalent metal current, J = H - W P flows in the conductor. If
    F injects div(J)/k into the metal sheet and T is the outward normal
    trace, combined divergence is F H - (T + F W) P. Replace the reactive
    scalar term for F H in the air operator by that for this charge.
    """
    from . import _projected

    divergence = [_sheets.divergence(body, k) for body in metals]
    metrics, lifts, trace, local, series, radial = [], [], {}, [], [], []
    for i, (body, layer) in enumerate(zip(metals, layers, strict=True)):
        if layer is None:
            metrics.append(None)
            empty = divergence[i].new_zeros((body.n, 0))
            lifts.append(empty)
            local.append(empty)
            series.append(empty)
            continue
        b = layer.outer_radius
        if isinstance(layer, _coverage.Coverage):
            shell = replace(body, a=layer.inner_radius)
            metric, sides, lift = _coverage.material(body, shell, layer, k, order)
        else:
            shell = body
            metric = _polarization.material(body, b, order=order)
            sides = _polarization.trace(body, b)
            lift = _projected.current(body, k, b, sides)
        metrics.append(metric)
        radial.append(_radial(shell, b, k, sides))
        lifts.append(lift)
        free = divergence[i] @ lift
        if shell.a == body.a:
            d = len(free)
            trace[i] = torch.cat((sides[:d] + free, sides[d:]))
        else:
            trace[i] = torch.cat((free, sides))
        local.append(_inductance(body, b, shell.a) @ lift)
        drop = resistance[i] if resistance else None
        if drop is None:
            series.append(torch.zeros_like(lift))
        else:
            series.append((drop @ lift.to(torch.complex128)) / (1j * ETA * k))

    # The projected operator already contains the FH-FH image. Only
    # reactions involving D = T + FW need the reflected scalar kernel.
    bound, free = _sheets.interactions(
        metals, shifts, layers, order, mutual_order, cache, k=k, trace=trace, pec=pec
    )
    w = torch.block_diag(*lifts)
    near = torch.block_diag(*local)
    # In the symmetric form the local correction is −2 Jᵀ Λ W P.
    # The series loss is Jᵀ R J. Both must use J, including on the drive.
    link = (free @ torch.block_diag(*divergence)).T - near
    bound = bound - 2 * (w.T @ near) - torch.block_diag(*radial)
    w = w.to(torch.complex128)
    link = link.to(torch.complex128)
    if any(x is not None for x in resistance):
        # A bare copper body beside a coated PEC one has only real
        # zero blocks in series. The current lift remains complex.
        metal = torch.block_diag(*series).to(w.dtype)
        link = link - metal
        bound = bound - w.T @ metal
    return (bound + bound.T) * 0.5, link, w, tuple(metrics)


@dataclass(frozen=True)
class Elimination:
    """Reduced impedance and sources, and the map back to physical currents."""

    radii: tuple
    impedance: torch.Tensor
    excitation: torch.Tensor
    field: torch.Tensor
    projection: torch.Tensor
    metrics: tuple
    losses: torch.Tensor

    def recover(self, equivalent):
        """Recover physical metal current and integrated jacket heat by drive column."""
        n = len(equivalent)
        y = self.field[:, :n] @ equivalent + self.field[:, n:]
        current = equivalent - self.projection @ y
        watts = []
        start = 0
        for i, metric in enumerate(self.metrics):
            if metric is None:
                watts.append(y.real.new_zeros(y.shape[1]))
                continue
            field = y[start : start + len(metric)]
            energy = field.real * (metric @ field.real) + field.imag * (metric @ field.imag)
            watts.append(self.losses[i] * energy.sum(dim=0))
            start += len(metric)
        result = torch.stack(watts)
        if not torch.isfinite(result).all() or not torch.isfinite(current).all():
            raise ArithmeticError("nonfinite current or heat in dielectric jacket")
        return current, result

    def apply(self, operators):
        """Add all self and mutual corrections before the common solve."""
        diagonal = list(operators.diagonal)
        lower = operators.lower.copy()
        sizes = [len(block) for block in diagonal[: operators.metals]]
        for i, row in enumerate(self.impedance.split(sizes, dim=0)):
            blocks = row.split(sizes, dim=1)
            diagonal[i] = diagonal[i] + blocks[i]
            for j in range(i):
                lower[i, j] = lower[i, j] + blocks[j]
        return replace(operators, diagonal=tuple(diagonal), lower=lower)


def eliminate(
    metals, k, layers, shifts, order, mutual_order, cache, *, drive, resistance=(), pec=False
):
    """Eliminate polarization from the projected system for all drive columns.

    With χ=εr−1, P=χy and A=jηk the field equation is
    (M + Bχ)y = Uᵀ H + Wᵀ f/A. The latter term follows because the
    source f acts on J, and matters even for a continuous covered feed.
    Using y keeps the air limit differentiable. The effective metal
    equation acquires the term A U χy on the left.
    """
    bound, link, w, metrics = _blocks(
        metals, k, layers, shifts, max(8, order), max(8, mutual_order), cache, resistance, pec=pec
    )
    metric = torch.block_diag(*(m for m in metrics if m is not None))
    contrast = torch.stack(
        [link.new_zeros(()) if layer is None else layer.epsilon_r - 1 for layer in layers]
    )
    chi = torch.cat([contrast[i].expand(len(m)) for i, m in enumerate(metrics) if m is not None])
    scale = metric.diagonal().rsqrt()
    lhs = metric + bound * chi
    factor = 1j * ETA * k
    rhs = torch.cat((link.T, (w.T @ drive) / factor), dim=1)
    field = torch.linalg.solve(scale[:, None] * lhs * scale, scale[:, None] * rhs)
    field = field * scale[:, None]
    delta = (factor * (link * chi)) @ field
    n = len(drive)
    drop = delta[:, :n]
    drop = (drop + drop.T) * 0.5
    if not torch.isfinite(delta).all():
        raise ArithmeticError("nonfinite dielectric jacket reaction")
    radii = tuple(None if layer is None else layer.outer_radius.item() for layer in layers)
    return Elimination(
        radii, drop, drive - delta[:, n:], field, w * chi, metrics, -(0.5 * ETA * k) * contrast.imag
    )
