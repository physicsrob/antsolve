"""Lumped ports, distributed RLC and internal conductor impedance on wire intervals."""

from dataclasses import dataclass
from fractions import Fraction
from math import pi

import torch

from ..kernels import NEC2
from ..kernels.loads import impedance
from .problem import (
    Conductivity,
    Distributed,
    FixedImpedance,
    Load,
    Parallel,
    Sampling,
    Series,
)


def _component(kind, leg, a, b, f1, f2, f3) -> Load:
    if kind in (0, 1):
        return (Series, Parallel)[kind](leg, f1, f2, f3, a, b)
    if kind in (2, 3):
        return Distributed(leg, f1, f2, f3, a, b, parallel=kind == 3)
    if kind == 4:
        return FixedImpedance(leg, complex(f1, f2), a, b)
    if kind == 5:
        return Conductivity(leg, f1, a, b)
    raise ValueError(f"unsupported load type {kind}")


def resolve(model, sampling: Sampling, *, start=0) -> tuple[Load, ...]:
    """Resolve the deck's original tag ranges before any internal subdivision."""
    if not model.loads:
        return ()
    segments = [
        (leg, Fraction(i, count), Fraction(i + 1, count))
        for leg, count in enumerate(sampling.counts)
        for i in range(count)
    ]
    # LOAD first applies cards to the entered geometry. Under symmetry the
    # first cell supplies every copy's impedance, including zero impedance.
    cell = model.cell_n
    tags = [w.tag for w in model.wires for _ in range(w.n)]
    result = []
    for kind, tag, first, last, *fields in model.loads:
        # A GF continuation can introduce a joint inside a saved leg.
        # Resolve selections using original numbers, then use the new leg map.
        first_allowed = start if tag or not first else 0
        matches = [i for i, t in enumerate(tags) if i >= first_allowed and (not tag or t == tag)]
        for index in matches[(first or 1) - 1 : last or first or None]:
            if index < cell:
                for i in range(index, len(tags), cell):
                    leg, a, b = segments[i]
                    result.append(_component(kind, leg, a, b, *fields))
    return tuple(result)


def _ohms(load: Load, length, radius, wavelength):
    """Evaluate LOAD once on the original support, including its RLC length scaling."""
    if isinstance(load, FixedImpedance):
        return length.new_tensor(load.impedance_ohm, dtype=torch.complex128)
    if isinstance(load, Conductivity):
        args = 5, load.conductivity_s_per_m, 0, 0
    elif isinstance(load, Distributed):
        args = (
            3 if load.parallel else 2,
            load.resistance_ohm_per_m,
            load.inductance_h_per_m,
            load.capacitance_f_per_m,
        )
    elif isinstance(load, (Series, Parallel)):
        args = (
            1 if isinstance(load, Parallel) else 0,
            load.resistance_ohm,
            load.inductance_h,
            load.capacitance_f,
        )
    else:
        raise TypeError("expected a wire load")
    return impedance(*args, length, radius, wavelength, NEC2)


def _variances(length):
    """Variances of sin(kt) and cos(kt) on each piece centered at t = 0."""
    x = (NEC2.two_pi / 2) * length
    sine = (1 - torch.sinc(2 * x / pi)) / 2
    cosine = 1 - sine - torch.sinc(x / pi).square()
    # For short pieces especially, subtracting the squared cosine mean
    # loses precision in a term of order x**4.
    q = x.square()
    small_sine = q * (1 / 3 + q * (-1 / 15 + q * (2 / 315 - q / 2835)))
    small_cosine = q.square() * (1 / 45 + q * (-1 / 315 + q * (1 / 4725 - 4 * q / 467775)))
    return torch.where(q < 0.01, small_sine, sine), torch.where(q < 0.01, small_cosine, cosine)


@dataclass(frozen=True, eq=False)
class Loads:
    """Sparse lumped ports and optional per-piece distributed impedance, in ohms."""

    pieces: torch.Tensor
    ports: torch.Tensor
    weights: torch.Tensor
    z: torch.Tensor
    distributed: torch.Tensor | None
    variances: tuple[torch.Tensor, torch.Tensor] | None
    multiply_loaded: bool

    def currents(self, values):
        """Apply the transpose of the voltage map to currents or current basis rows."""
        shape = (self.z.numel(), *values.shape[1:])
        weights = self.weights if values.ndim == 1 else self.weights[:, None]
        return values.new_zeros(shape).index_add(0, self.ports, weights * values[self.pieces])

    def _work(self, terminal, b, c):
        """The same quadratic forms give the tested voltage drop and complex work."""
        if self.z.numel():
            yield self.z, self.currents(terminal)
        if self.distributed is not None:
            yield self.distributed, terminal
            if self.variances is not None:
                # Mean, sine and mean-free cosine are mutually orthogonal.
                sine, cosine = self.variances
                yield self.distributed * sine, b
                yield self.distributed * cosine, c

    def loss_w(self, terminal, abc):
        terms = self._work(terminal, abc[1], abc[2])
        return 0.5 * sum((z.real * i.abs().square()).sum() for z, i in terms)

    def diagonal(self, plan):
        """One original interval per wire unknown, as required by native NGF."""
        if self.z.numel() != self.pieces.numel():
            raise ValueError("a subdivided port is not a diagonal load")
        values = (
            self.distributed if self.distributed is not None else torch.zeros_like(plan.voltage)
        )
        return values.index_add(0, self.pieces, self.z)

    def collocation(self, plan, geometry, basis):
        if self.z.numel() == self.pieces.numel():
            # One piece per lumped load is the historical diagonal operation.
            return plan.assemble(geometry, basis, loads=self.diagonal(plan))

        # At each port combine the center-current contributions of all
        # neighboring basis functions. The current scale lambda cancels
        # the 1/lambda in the negative voltage RHS of NEC-2.
        w = self.weights.new_zeros((self.z.numel(), plan.n))
        w[self.ports, self.pieces] = self.weights
        terminal = sum(w[:, j] * (a + c) for j, a, _, c in basis)
        rows = -self.weights * self.z[self.ports] / geometry.length[self.pieces]
        matrix = plan.assemble(geometry, basis, loads=self.distributed)
        return matrix.index_add(0, self.pieces, rows[:, None] * terminal[self.ports])

    def galerkin_drop(self, mean, trial, terminal, abc):
        """Test load voltages due to a known current outside the ordinary trial space."""
        tests = self._work(mean, trial[:, 1], trial[:, 2])
        sources = self._work(terminal, abc[1], abc[2])
        return sum(
            test.mH @ (z * current) for (z, test), (_, current) in zip(tests, sources, strict=True)
        )

    def galerkin(self, matrix, mean, trial):
        for z, current in self._work(mean, trial[:, 1], trial[:, 2]):
            matrix = matrix + current.mH @ (z[:, None] * current)
        return matrix


def prepare(
    loads: tuple[Load, ...], sampling: Sampling, geometry, *, integrated: bool
) -> Loads | None:
    """Keep single components separate from impedance distributed along the wire."""
    if not loads:
        return None
    groups = {}
    local_indices, local_values = [], []
    active = set()
    warning = False
    for load, (s, weights) in zip(loads, sampling.weights(loads), strict=True):
        key = s.start, s.stop
        length = geometry.length[s].sum()
        z = _ohms(load, length, geometry.radius[s.start], geometry.wavelength)
        if isinstance(load, (Distributed, Conductivity)):
            # The equivalent impedance is spread uniformly along the original
            # interval. Each child sees its own current and length fraction.
            local_indices.extend(range(*key))
            local_values.append(z * length.new_tensor(weights))
        else:
            if key in groups:
                z = groups[key][0] + z
            groups[key] = z, weights
        if len(loads) > 1 and not warning:
            # NEC warns only if a prior load left nonzero impedance there.
            support = range(*key)
            warning = not active.isdisjoint(support)
            if (z.real.abs() + z.imag.abs()) > 1e-20 * length:
                active.update(support)

    def indices(values):
        return geometry.length.new_tensor(values, dtype=torch.long)

    zero = torch.zeros_like(geometry.length, dtype=torch.complex128)
    distributed = variances = None
    if local_values:
        distributed = zero.index_add(0, indices(local_indices), torch.cat(local_values))
        if not torch.isfinite(distributed).all():
            raise ArithmeticError("nonfinite distributed impedance")
        if integrated:
            variances = _variances(geometry.length)
    pieces, ports, fractions, values = [], [], [], []
    for port, ((start, end), (z, weights)) in enumerate(groups.items()):
        pieces.extend(range(start, end))
        ports.extend([port] * len(weights))
        fractions.extend(weights)
        values.append(z)
    impedances = torch.stack(values) if values else zero[:0]
    if not torch.isfinite(impedances).all():
        raise ArithmeticError("nonfinite lumped impedance")
    return Loads(
        indices(pieces),
        indices(ports),
        geometry.length.new_tensor(fractions),
        impedances,
        distributed,
        variances,
        warning,
    )
