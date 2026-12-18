"""Attach ideal two-ports and measure CP on the original voltage supports."""

from dataclasses import dataclass
from fractions import Fraction

import numpy as np
import torch

from necneo.kernels import NEC2, Geometry
from necneo.kernels.arrays import snapshot
from necneo.networks import Asymmetry, Network, _admittance, _asymmetry, _floating_voltages
from necneo.requests import Execution
from necneo.results import Port

from .problem import ChargeDiscontinuity, Prepared, Response, Sampling, checked_response, excite


@dataclass(frozen=True)
class Connections:
    """Source currents include the circuit. Connection currents enter the antenna."""

    source_current_a: torch.Tensor
    networks: tuple[Network, ...] = ()
    terminals: tuple[Port, ...] = ()
    network_loss: float = 0.0
    kcl_error: float = 0.0
    asymmetry: Asymmetry | None = None
    network_pivots: tuple[tuple[int, float], ...] = ()
    coupling_currents: np.ndarray | None = None


def drive(
    system: Prepared, sampling: Sampling, event: Execution, original: Geometry
) -> tuple[Response, Connections]:
    """Use the work-conjugate current of each full interval, including passive probes."""
    feeds = tuple(i for _, i in event.feeds)
    applied = tuple(complex(v) for _, _, v in event.model.sources)

    if event.source_kind == 5:
        # EX 5 addresses the first endpoint of the entered segment.
        (number,), (peak,), (count,) = feeds, applied, sampling.counts
        source = ChargeDiscontinuity(Fraction(number - 1, count), peak)
        response = checked_response(system.discontinuity(source), 1, sampling)
        return response, Connections(response.port_currents_a)

    cards = event.networks
    if not cards:
        # A zero voltage adds no field. Even when the driven port is a CP
        # target, its probe supplies only a measurement in declaration order.
        targets = tuple(i for _, _, i in event.coupling)
        sources = tuple(
            sampling.voltage_on_segment(i, v)
            for i, v in zip(feeds + targets, applied + (0j,) * len(targets), strict=True)
        )
        response = excite(system, sources, sampling)
        currents = response.port_currents_a
        probes = snapshot(currents[len(feeds) :]) if targets else None
        return response, Connections(currents[: len(feeds)], coupling_currents=probes)

    names = dict.fromkeys(i for card in cards for i in (card.first, card.second))
    floating = tuple(i for i in names if i not in feeds)
    connected = tuple(i for i in names if i in feeds)
    segments = feeds + floating
    loc = {s: i for i, s in enumerate(segments)}
    voltage = torch.tensor(applied, dtype=torch.complex128, device="cpu")
    circuit = voltage.new_zeros((len(segments), len(segments)))
    resolved = []
    for card in cards:
        i, j = loc[card.first], loc[card.second]
        declaration, a, b, d = _admittance(card, original, NEC2.two_pi)
        resolved.append(declaration)
        circuit[i, i] += a
        circuit[i, j] += b
        circuit[j, i] += b
        circuit[j, j] += d

    # Preserve the two mutual terms independently, including any measured
    # asymmetry. The diagnostic follows first occurrence on the cards.
    antenna = system.multiport(tuple(sampling.voltage_on_segment(s, 1) for s in segments))
    wire = antenna.admittance_s
    if wire.shape != circuit.shape or wire.device != circuit.device or wire.dtype != circuit.dtype:
        raise ValueError("expected a square complex128 antenna admittance matrix on the CPU")
    if not torch.isfinite(wire).all():
        raise ArithmeticError("nonfinite antenna admittance")
    diagnostic = None
    pivots = ()
    if event.asymmetry:
        order = tuple(names) + tuple(i for i in feeds if i not in names)
        diagnostic = _asymmetry(wire, order, loc)
    if floating:
        lengths = original.length[[i - 1 for i in floating]]
        extra, pivots = _floating_voltages(wire, circuit, voltage, lengths)
        voltage = torch.cat((voltage, extra))

    response = checked_response(antenna.excite(voltage), len(segments), sampling)
    wire_current = response.port_currents_a
    circuit_current = circuit @ voltage
    total = wire_current + circuit_current
    source, residual = total[: len(feeds)], total[len(feeds) :]
    kcl = torch.linalg.vector_norm(residual) / torch.linalg.vector_norm(source).clamp_min(1e-30)
    if not kcl <= 1e-10:
        raise ArithmeticError("Excessive circuit residual")
    loss = torch.vdot(voltage, circuit_current).real / 2
    if not torch.isfinite(loss):
        raise ArithmeticError("nonfinite network loss")
    tags = event.tags
    terminals = tuple(
        Port(tags[s - 1], s, complex(voltage[loc[s]]), complex(wire_current[loc[s]]))
        for s in floating + connected
    )
    resolved.sort(key=lambda card: card.kind != cards[0].kind)
    return response, Connections(
        source,
        networks=tuple(resolved),
        terminals=terminals,
        network_loss=float(loss),
        kcl_error=float(kcl),
        asymmetry=diagnostic,
        network_pivots=pivots,
    )
