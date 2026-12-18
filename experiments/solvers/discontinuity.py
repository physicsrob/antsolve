"""A QDSRC current with a prescribed derivative jump at a wire boundary."""

from dataclasses import dataclass
from math import pi

import torch
from torch.nn.functional import pad

from necneo.kernels import NEC2

from .problem import ChargeDiscontinuity, Conditions, Conductivity, Sampling


def eligible(sampling: Sampling, conditions: Conditions):
    """A later EX 5 drive can reuse this operator within the historical scope."""
    return (
        len(sampling.counts) == 1
        and sampling.counts[0] >= 3
        and conditions.ground is None
        and not conditions.patches
        and not conditions.extended_kernel
        and all(isinstance(load, Conductivity) for load in conditions.loads)
    )


def _basis(length):
    """TBF with the first end disconnected, no cap, and one forward neighbour.

    The two pieces have equal radii, so the two radius factors cancel. Their
    lengths may differ. In particular, the right junction sum uses the
    neighbour's length even when the driven piece was left unrefined.
    """
    d = NEC2.pi * length
    s, c = torch.sin(d), torch.cos(d)
    sd, cd = 2 * s * c, c * c - s * s
    q = 4 * d * d
    omc = torch.where(d <= 0.015, ((1.3888889e-3 * q - 4.1666666667e-2) * q + 0.5) * q, 1 - cd)
    aq = -omc[0] / (sd[0] + cd[0] * omc[1] / sd[1])
    a = torch.stack((-torch.ones_like(aq), -aq / sd[1]))
    b = torch.stack(((s[0] + aq * c[0]) / cd[0], aq / (2 * c[1])))
    cosine = torch.stack(((c[0] + aq * s[0]) / cd[0], aq / (2 * s[1])))
    return a, b, cosine


@dataclass(frozen=True, eq=False)
class Temporary:
    """One normalized source column and its additive physical current in amperes."""

    index: int
    peak_v: complex
    phase: torch.Tensor
    basis: tuple[torch.Tensor, ...]
    strength: torch.Tensor
    abc: tuple[torch.Tensor, ...]
    mean: torch.Tensor

    def port(self, abc):
        """Evaluate the starred port at the negative end of the driven piece."""
        a, b, c = abc
        i = self.index
        return a[i] - b[i] * self.phase.sin() + c[i] * self.phase.cos()

    def collocation(self, plan, geometry, loads):
        # No center samples the impressed point voltage. Project the two
        # temporary basis pieces and include the historical local LD 5 term.
        column = [
            (plan.idx[self.index + j : self.index + j + 1], *(v[j : j + 1] for v in self.basis))
            for j in range(2)
        ]
        z = None if loads is None else loads.distributed
        action = plan.block(geometry, column, slice(None), "legacy", z, columns=slice(None))
        return -action[:, 0] * self.strength

    def galerkin(self, columns, trial, mean, loads):
        # The weak tests include the feed boundary. Integrating the impressed
        # point voltage gives V times the conjugate of the test's trace there.
        i = self.index
        center, b, c = trial[i]
        trace = center - b * self.phase.sin() - 2 * c * (self.phase / 2).sin().square()
        a, b, c = (v[i : i + 2] for v in self.abc)
        local = torch.stack((a + c, b, c), 1).flatten()
        drop = columns @ local
        if loads is not None:
            drop = drop + loads.galerkin_drop(mean, trial, self.mean, self.abc)
        return self.peak_v * trace.conj() - drop


def _index(sampling, fraction):
    n = sampling.counts[0]
    position = fraction * n
    if position.denominator != 1 or not 0 < position < n - 1:
        raise ValueError("EX 5 requires the first endpoint of an interior wire interval")
    return sum(sampling.parts[: int(position)])


def jump_columns(tested, sampling, positions):
    """Each temporary source occupies two adjacent pieces with three functions each."""
    indices = None if positions is None else {_index(sampling, position) for position in positions}
    if indices is None or len(indices) * 2 >= tested.shape[0]:
        # Retain the whole map for arbitrary drives or an extensive source sweep.
        return lambda i: tested[:, 3 * i : 3 * (i + 2)]
    # A view would keep all 3 n² entries alive for even a single feed.
    blocks = {i: tested[:, 3 * i : 3 * (i + 2)].clone() for i in indices}
    return blocks.__getitem__


def temporary(geometry, sampling: Sampling, conditions: Conditions, source: ChargeDiscontinuity):
    """Place the jump at the original boundary, using the actual child lengths."""
    if not eligible(sampling, conditions):
        raise ValueError("EX 5 requires one free-space wire with optional LD 5")
    if conditions.jump_positions is not None and source.position not in conditions.jump_positions:
        raise ValueError("discontinuity position outside this preparation's scheduled drives")
    i = _index(sampling, source.position)
    basis = _basis(geometry.length[i : i + 2])
    phase = (NEC2.two_pi / 2) * geometry.length[i]
    derivative = basis[1][0] * phase.cos() + basis[2][0] * phase.sin()
    scale = (
        (torch.log(geometry.length[i] / geometry.radius[i]) - 1) * derivative * geometry.wavelength
    )
    strength = -0.01666666667j * source.peak_v / scale
    if not torch.isfinite(strength):
        raise ValueError("singular EX 5 normalization")

    padding = (i, geometry.length.numel() - i - 2)
    abc = tuple(pad(v * strength * geometry.wavelength, padding) for v in basis)
    mean = abc[0] + abc[2] * torch.sinc(NEC2.two_pi * geometry.length / (2 * pi))
    return Temporary(i, source.peak_v, phase, basis, strength, abc, mean)
