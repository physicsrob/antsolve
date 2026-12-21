"""Finite, electrically thin insulation on continuous round tubes.

Eliminate the static polarization variables from the *joint* charge
energy, retaining their response for a separate integral of jacket loss.
All metal charges interact with the jackets. Detached dielectric walls
and ground couple via the solved metal currents. The equivalent electric
current of a transmission surface alone does not give the physical charge
of the dielectric. There is no separate radiation basis in the jacket.
"""

from dataclasses import dataclass, replace
from math import isfinite

import numpy as np
import torch

from ..axial import Jacket
from . import _polarization, gradients, round
from .assembly import live
from .types import ETA, _shape, _tensor


def _layer(tube, k, value):
    if value is None:
        return None
    if not isinstance(tube, round.RoundTube):
        raise ValueError("a jacket requires a RoundTube")
    if not isinstance(value, Jacket):
        raise TypeError("give a Jacket or None for each metal body")
    if any(x is not None for x in (value.start, value.end, value.inner_radius)):
        raise ValueError(
            "a routed jacket must cover the whole tube flush to the metal and both rims. "
            "Omit start, end and inner_radius"
        )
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
    if not k * b * abs(epsilon.item()) ** 0.5 <= 0.05:
        raise ValueError("electrically thin jacket requires k * outer_radius * sqrt(|εr|) <= 0.05")
    return Jacket(radius, epsilon)


def layers(metals, k, value):
    """Parse complete coatings in the same order as conductivities."""
    if value is None:
        return (None,) * len(metals)
    values = value if isinstance(value, (tuple, list)) else (value,)
    if len(values) != len(metals):
        raise ValueError("give one Jacket or None per metal body")
    return tuple(_layer(tube, k, spec) for tube, spec in zip(metals, values, strict=True))


def differentiable(layers):
    return any(live((s.outer_radius, s.epsilon_r)) for s in layers if s is not None)


def _charges(body):
    if isinstance(body, round.RoundTube):
        return _polarization.sizes(body)[0]
    return len(body.triangles)


def workspace(metals, layers, shifts, order, matrix_limit):
    """Budget the joint charge solve, including interactions between jackets."""
    if not any(layers):
        return 0
    n = sum(s.n for s in metals)
    d = sum(_charges(s) for s in metals)
    w, coated, tables = 0, 0, 0
    for tube, layer in zip(metals, layers, strict=True):
        if layer is None:
            continue
        q, size = _polarization.sizes(tube)
        w += size
        coated += q
        tables += _polarization.workspace(tube, layer.outer_radius, order, matrix_limit)
    largest = max(8 * (2 * coated) ** 2, 16 * w**2, 16 * d**2, 16 * n**2)
    if matrix_limit is not None and largest > matrix_limit:
        raise ValueError(
            f"jacket matrix needs {largest} bytes, exceeding max_matrix_bytes={matrix_limit}"
        )
    # Real sheets and trace, material metric and coupling, complex LU
    # factors, responses, divergence lifts and the added metal matrix.
    track = differentiable(layers) or (len(metals) > 1 and live(shifts[: len(metals)]))
    work = 16 * (5 * w**2 + 5 * w * d + 2 * w * n + (d + n) ** 2)
    cross = 8 * coated * (2 * d + 2 * coated)
    return tables + cross * (3 if track else 1) + work * (2 if track else 1)


def _gram(tube, radius, order, cache):
    from . import _shell

    # Only fixed NumPy data may survive a solve. Keep one radius per tube.
    def evaluate(x, derivative):
        b = x.item()
        entry = cache.get(tube)
        if not derivative and entry is not None and entry[0] == b:
            return torch.from_numpy(entry[1])
        array = _shell.gram(tube, b, order=order, derivative=derivative)
        if derivative:
            return torch.from_numpy(array[None])
        cache[tube] = (b, array)
        return torch.from_numpy(array)

    if live(radius):
        return gradients._Matrix.apply(evaluate, radius.reshape(1))
    return evaluate(radius, False)


def _mutual(target, source, offset, rt, rs, order):
    """One metal sheet against one round sheet, including shape slopes."""
    from . import _shell_face, _shell_pair

    def evaluate(x, derivative):
        data = x.numpy(force=True)
        if rt is None:
            array = _shell_face.gram(
                target, source, data[3], data[:3], order=order, derivative=derivative
            )
        else:
            array = _shell_pair.gram(
                target, source, data[3], data[4], data[:3], order=order, derivative=derivative
            )
        return torch.from_numpy(array)

    radii = rs[None] if rt is None else torch.stack((rt, rs))
    params = torch.cat((offset, radii))
    if live(params):
        return gradients._Matrix.apply(evaluate, params)
    return evaluate(params, False)


def _radii(tube, layer):
    if not isinstance(tube, round.RoundTube):
        return (None,)
    a = _tensor(tube.a, "metal radius", real=True)
    return (a,) if layer is None else (a, layer.outer_radius)


def _interactions(metals, shifts, layers, order, mutual_order, cache):
    """Project G once per pair to the bound and free charge spaces.

    The left index always carries a jacket. Include bare metal in the
    free-charge columns. All columns of one jacket see every other one.
    """
    trace = {i: _polarization.trace(metals[i]) for i, j in enumerate(layers) if j is not None}
    sheets = {}
    for i in trace:
        body = metals[i]
        sheets[i, i] = _gram(body, layers[i].outer_radius, order, cache)
        for j, other in enumerate(metals):
            if j <= i and j in trace:
                continue
            offset = shifts[j] - shifts[i]
            # A faceted metal must be the target of the mixed integral.
            rows = [
                torch.cat(
                    [
                        _mutual(other, body, offset, rt, rs, mutual_order)
                        for rs in _radii(body, layers[i])
                    ],
                    dim=1,
                )
                for rt in _radii(other, layers[j])
            ]
            block = torch.cat(rows)
            sheets[i, j] = block.T
            if j in trace:
                sheets[j, i] = block

    bound, free = [], []
    for i, test in trace.items():
        projected = [test.T @ sheets[i, j] for j in range(len(metals))]
        bound.append(torch.cat([projected[j] @ trial for j, trial in trace.items()], dim=1))
        free.append(
            torch.cat([x[:, : _charges(metals[j])] for j, x in enumerate(projected)], dim=1)
        )
    interaction = torch.cat(bound)
    return 0.5 * (interaction + interaction.T), torch.cat(free).to(torch.complex128)


def _divergence(body, k):
    """Map metal current to charge coefficients, including divergence/k."""
    lift = np.zeros((_charges(body), body.n))
    if isinstance(body, round.RoundTube):
        row, col, weight = round.triplets(body, k)[1]
        lift[row, col] = weight
    else:
        # Each RWG half-edge has signed unit integrated divergence.
        row, local = np.nonzero(body.mapping)
        edges = body.mapping[row, local]
        lift[row, abs(edges) - 1] = np.sign(edges) / k
    return torch.from_numpy(lift).to(torch.complex128)


@dataclass(frozen=True)
class Reaction:
    radii: tuple
    impedance: torch.Tensor
    field: torch.Tensor
    metrics: tuple
    losses: torch.Tensor

    def heat(self, currents):
        """Integrate ω ε₀ (−Im εr) |E|²/2 in each jacket with peak phasors."""
        y = self.field @ torch.cat(currents[: len(self.radii)])
        watts = []
        start = 0
        for i, metric in enumerate(self.metrics):
            if metric is None:
                watts.append(y.real.new_zeros(()))
                continue
            field = y[start : start + len(metric)]
            energy = torch.vdot(field.real, metric @ field.real) + torch.vdot(
                field.imag, metric @ field.imag
            )
            watts.append(self.losses[i] * energy)
            start += len(metric)
        result = torch.stack(watts)
        if not torch.isfinite(result).all():
            raise ArithmeticError("nonfinite jacket heat")
        return result

    def apply(self, operators):
        """Add self and mutual corrections before the common solve."""
        diagonal = list(operators.diagonal)
        lower = operators.lower.copy()
        sizes = [len(block) for block in diagonal[: operators.metals]]
        for i, row in enumerate(self.impedance.split(sizes, dim=0)):
            blocks = row.split(sizes, dim=1)
            diagonal[i] = diagonal[i] + blocks[i]
            for j in range(i):
                lower[i, j] = lower[i, j] + blocks[j]
        return replace(operators, diagonal=tuple(diagonal), lower=lower)


def reaction(metals, k, layers, shifts, order, mutual_order, cache):
    """Schur complement of the static polarization for all metal paths.

    Let D be divergence/k, T the bound-charge trace, G the Coulomb
    Gram and M the material metric. Solve in field units so zero
    contrast remains regular. With a separate χ in each layer the
    equation is (M + Tᵀ G T χ) E = Tᵀ G D I. The induced voltage
    uses χ E, so the total correction is reciprocal even when the
    permittivities differ.
    """
    if not any(layers):
        return None
    # Very thin layers require resolving a small difference between
    # opposing charges even on a coarse metal mesh.
    order = max(8, order)
    interaction, coupling = _interactions(
        metals, shifts, layers, order, max(8, mutual_order), cache
    )
    metrics = tuple(
        None if layer is None else _polarization.material(tube, layer.outer_radius, order=order)
        for tube, layer in zip(metals, layers, strict=True)
    )
    metric = torch.block_diag(*(m for m in metrics if m is not None))
    contrast = torch.stack(
        [coupling.new_zeros(()) if layer is None else layer.epsilon_r - 1 for layer in layers]
    )
    chi = torch.cat([contrast[i].expand(len(m)) for i, m in enumerate(metrics) if m is not None])
    # The spread of panel lengths can be many orders of magnitude. Scale
    # each trial function to unit material energy before factoring.
    scale = metric.diagonal().rsqrt()
    lhs = metric + interaction * chi
    response = torch.linalg.solve(scale[:, None] * lhs * scale, scale[:, None] * coupling)
    response = response * scale[:, None]
    kernel = (1j * ETA * k) * (coupling.T @ (chi[:, None] * response))
    divergence = torch.block_diag(*(_divergence(tube, k) for tube in metals))
    drop = divergence.T @ kernel @ divergence
    drop = (drop + drop.T) * 0.5
    if not torch.isfinite(drop).all():
        raise ArithmeticError("nonfinite dielectric jacket reaction")
    radii = tuple(None if layer is None else layer.outer_radius.item() for layer in layers)
    return Reaction(radii, drop, response @ divergence, metrics, -(0.5 * ETA * k) * contrast.imag)


def correction(tube, k, outer_radius, epsilon_r, *, order=10):
    """Additive impedance matrix in ohms for independent assembly checks."""
    bodies = (round.snapshot(tube),)
    coatings = layers(bodies, k, Jacket(outer_radius, epsilon_r))
    return reaction(bodies, k, coatings, (), order, order, {}).impedance
