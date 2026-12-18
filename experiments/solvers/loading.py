"""Attach one series impedance to each physical interval named by LD 0."""

from dataclasses import dataclass
from fractions import Fraction

import torch

from necneo.kernels import NEC2
from necneo.kernels.loads import impedance

from .problem import Sampling, Series


def resolve(model, sampling: Sampling) -> tuple[Series, ...]:
    """Resolve the deck's original tag ranges before any internal subdivision."""
    if not model.loads:
        return ()
    segments = [
        (wire.tag, leg, Fraction(i, count), Fraction(i + 1, count))
        for leg, (wire, count) in enumerate(zip(model.wires, sampling.counts, strict=True))
        for i in range(count)
    ]
    # LOAD first applies cards to the entered geometry. Under symmetry the
    # first cell supplies every copy's impedance, including zero impedance.
    cell = model.cell_n
    result = []
    for kind, tag, first, last, resistance, inductance, capacitance in model.loads:
        if kind != 0:
            raise ValueError("expected series LD 0")
        matches = [i for i, segment in enumerate(segments) if not tag or segment[0] == tag]
        for index in matches[(first or 1) - 1 : last or first or None]:
            if index < cell:
                for i in range(index, len(segments), cell):
                    _, leg, a, b = segments[i]
                    result.append(Series(leg, resistance, inductance, capacitance, a, b))
    return tuple(result)


@dataclass(frozen=True, eq=False)
class Loads:
    """Sparse weights from load ports to internal pieces and impedances in ohms."""

    pieces: torch.Tensor
    ports: torch.Tensor
    weights: torch.Tensor
    z: torch.Tensor
    multiply_loaded: bool

    def currents(self, values):
        """Apply the transpose of the voltage map to currents or current basis rows."""
        shape = (self.z.numel(), *values.shape[1:])
        weights = self.weights if values.ndim == 1 else self.weights[:, None]
        return values.new_zeros(shape).index_add(0, self.ports, weights * values[self.pieces])

    def loss_w(self, terminal):
        return 0.5 * (self.z.real * self.currents(terminal).abs().square()).sum()

    def collocation(self, plan, geometry, basis):
        if self.z.numel() == self.pieces.numel():
            # A single piece per load is the historical diagonal operation.
            diagonal = torch.zeros_like(plan.voltage).index_add(0, self.pieces, self.z)
            return plan.assemble(geometry, basis, loads=diagonal)

        # At each port combine the center-current contributions of all
        # neighboring basis functions. The current scale lambda cancels
        # the 1/lambda in the negative voltage RHS of NEC-2.
        w = self.weights.new_zeros((self.z.numel(), plan.n))
        w[self.ports, self.pieces] = self.weights
        terminal = sum(w[:, j] * (a + c) for j, a, _, c in basis)
        rows = -self.weights * self.z[self.ports] / geometry.length[self.pieces]
        matrix = plan.assemble(geometry, basis)
        return matrix.index_add(0, self.pieces, rows[:, None] * terminal[self.ports])

    def galerkin(self, matrix, mean):
        # The integrated voltage operator is the adjoint of the work-current map.
        terminal = self.currents(mean)
        return matrix + terminal.mH @ (self.z[:, None] * terminal)


def prepare(loads: tuple[Series, ...], sampling: Sampling, geometry) -> Loads | None:
    """Sum series impedances at coincident supports. Retain the live frequency."""
    if not loads:
        return None
    groups = {}
    active = set()
    warning = False
    for load, (s, weights) in zip(loads, sampling.weights(loads), strict=True):
        key = s.start, s.stop
        length = geometry.length[s].sum()
        z = impedance(
            0,
            load.resistance_ohm,
            load.inductance_h,
            load.capacitance_f,
            length,
            geometry.radius[s.start],
            geometry.wavelength,
            NEC2,
        )
        if key in groups:
            z = groups[key][0] + z
        groups[key] = z, weights
        if len(loads) > 1 and not warning:
            # NEC warns only if a prior load left nonzero impedance there.
            support = range(*key)
            warning = not active.isdisjoint(support)
            if (z.real.abs() + z.imag.abs()) > 1e-20 * length:
                active.update(support)

    pieces, ports, fractions, values = [], [], [], []
    for port, ((start, end), (z, weights)) in enumerate(groups.items()):
        pieces.extend(range(start, end))
        ports.extend([port] * len(weights))
        fractions.extend(weights)
        values.append(z)
    impedances = torch.stack(values)
    if not torch.isfinite(impedances).all():
        raise ArithmeticError("nonfinite series impedance")
    return Loads(
        geometry.length.new_tensor(pieces, dtype=torch.long),
        geometry.length.new_tensor(ports, dtype=torch.long),
        geometry.length.new_tensor(fractions),
        impedances,
        warning,
    )
