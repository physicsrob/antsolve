"""Attach ideal two-ports and measure CP on the original voltage supports."""

from dataclasses import dataclass
from fractions import Fraction

import numpy as np
import torch

from ..kernels import NEC2, Geometry
from ..kernels.arrays import snapshot
from ..networks import Asymmetry, Circuit, Network
from ..requests import Execution
from ..results import Port
from .problem import (
    ChargeDiscontinuity,
    Prepared,
    Response,
    Sampling,
    checked_response,
    excite,
)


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


def jump_position(event: Execution, sampling: Sampling) -> Fraction:
    """EX 5 addresses the first endpoint of the entered segment."""
    ((_, number),), (count,) = event.feeds, sampling.counts
    return Fraction(number - 1, count)


def drive(
    system: Prepared, sampling: Sampling, event: Execution, original: Geometry
) -> tuple[Response, Connections]:
    """Use the work-conjugate current of each full interval, including passive probes."""
    feeds = tuple(i for _, i in event.feeds)
    applied = tuple(complex(v) for _, _, v in event.model.sources)

    if event.source_kind == 5:
        (peak,) = applied
        source = ChargeDiscontinuity(jump_position(event, sampling), peak)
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

    drive = torch.tensor(applied, dtype=torch.complex128, device="cpu")
    circuit = Circuit(cards, feeds, original, drive, NEC2.two_pi)
    sources = tuple(sampling.voltage_on_segment(s, 1) for s in circuit.segments)
    antenna = system.multiport(sources)
    voltage, diagnostic, pivots = circuit.voltages(antenna.admittance_s, asymmetry=event.asymmetry)
    response = checked_response(antenna.excite(voltage), len(sources), sampling)
    measured = circuit.measure(voltage, response.port_currents_a)
    tags = event.tags
    terminals = tuple(
        Port(tags[s - 1], s, complex(v), complex(i))
        for s, v, i in zip(
            circuit.terminal_segments,
            measured.terminal_voltage,
            measured.terminal_current,
            strict=True,
        )
    )
    return response, Connections(
        measured.source_current,
        networks=circuit.networks,
        terminals=terminals,
        network_loss=float(measured.network_loss),
        kcl_error=float(measured.kcl_error),
        asymmetry=diagnostic,
        network_pivots=pivots,
    )
