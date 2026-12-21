"""Finite, electrically thin insulation on one continuous round tube.

Eliminate the static polarization variables from the *joint* charge
energy, retaining their response for a separate integral of jacket loss.
The outgoing waves, external interactions and ground still use the full
metal current. There is no independent radiation basis in the jacket.
"""

from dataclasses import dataclass
from math import isfinite

import numpy as np
import torch

from ..axial import Jacket
from . import _polarization, round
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
    if not torch.isfinite(epsilon) or epsilon.real < 1 or epsilon.imag > 0:
        raise ValueError("jacket epsilon_r requires finite real part >= 1 and imaginary part <= 0")
    if not k * b * abs(epsilon.item()) ** 0.5 <= 0.05:
        raise ValueError("electrically thin jacket requires k * outer_radius * sqrt(|εr|) <= 0.05")
    return Jacket(b if not live(radius) else radius, epsilon)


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


def workspace(metals, layers, matrix_limit):
    """Account for the dense polarization elimination before any integration."""
    estimate = 0
    for tube, layer in zip(metals, layers, strict=True):
        if layer is None:
            continue
        d, w = _polarization.sizes(tube)
        largest = max(8 * (2 * d) ** 2, 16 * w**2)
        if matrix_limit is not None and largest > matrix_limit:
            raise ValueError(
                f"jacket matrix needs {largest} bytes, exceeding max_matrix_bytes={matrix_limit}"
            )
        # Two real sheets, trace, projected and material Grams, complex
        # system and LU factors, responses, divergence lifts and voltage.
        n = tube.n
        live_layer = live((layer.outer_radius, layer.epsilon_r))
        work = 16 * (5 * w**2 + 5 * w * d + 2 * w * n + (d + n) ** 2)
        estimate += 8 * (2 * d) ** 2 + work * (2 if live_layer else 1)
        # Angular and radial quadrature workspaces at a bend.
        estimate += (tube.m + 1) * 256 * 24 * 8 * 32
    return estimate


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
        from .gradients import _Matrix

        return _Matrix.apply(evaluate, radius.reshape(1))
    return evaluate(radius, False)


@dataclass(frozen=True)
class Reaction:
    radius: float
    impedance: torch.Tensor
    field: torch.Tensor
    metric: torch.Tensor
    loss: torch.Tensor

    def heat(self, current):
        """Integrate ω ε₀ (−Im εr) |E|²/2 with peak phasors."""
        y = self.field @ current
        energy = torch.vdot(y.real, self.metric @ y.real) + torch.vdot(y.imag, self.metric @ y.imag)
        return self.loss * energy


def reaction(tube, k, layer, order, cache):
    """Schur complement of the two charge sheets for a single path.

    Let d be divergence/k, T the bound-charge trace, G the Coulomb Gram
    and M the material metric. The polarization sees the field from the
    inner sheet. Use field, not polarization, as the unknown so zero
    contrast remains regular and differentiable.
    """
    if layer is None:
        return None
    b = _tensor(layer.outer_radius, "jacket outer_radius", real=True)
    chi = layer.epsilon_r - 1
    d, _ = _polarization.sizes(tube)
    trace = _polarization.trace(tube)
    metric = _polarization.material(tube, b, order=order)
    gram = _gram(tube, b, order, cache)
    projected = trace.T @ gram
    interaction = projected @ trace
    coupling = projected[:, :d].to(torch.complex128)
    # The spread of panel lengths can be many orders of magnitude. Scale
    # each trial function to unit material energy before factoring.
    scale = metric.diagonal().rsqrt()
    lhs = metric + chi * ((interaction + interaction.T) * 0.5)
    response = (
        torch.linalg.solve(
            scale[:, None] * lhs * scale,
            scale[:, None] * coupling,
        )
        * scale[:, None]
    )
    kernel = (1j * ETA * k) * chi * (coupling.T @ response)
    row, col, weight = round.triplets(tube, k)[1]
    lift = np.zeros((d, tube.n))
    lift[row, col] = weight
    divergence = torch.from_numpy(lift).to(torch.complex128)
    drop = divergence.T @ kernel @ divergence
    drop = (drop + drop.T) * 0.5
    if not torch.isfinite(drop).all():
        raise ArithmeticError("nonfinite dielectric jacket reaction")
    return Reaction(b.item(), drop, response @ divergence, metric, -(0.5 * ETA * k) * chi.imag)


def correction(tube, k, outer_radius, epsilon_r, *, order=10):
    """Additive impedance matrix in ohms for independent assembly checks."""
    tube = round.snapshot(tube)
    layer = _layer(tube, k, Jacket(outer_radius, epsilon_r))
    return reaction(tube, k, layer, order, {}).impedance
