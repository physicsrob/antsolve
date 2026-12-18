"""Checkout-only solver interface. Existing necneo calls remain unchanged."""

from abc import ABC, abstractmethod
from collections.abc import Iterable, Iterator, Mapping
from functools import partial

import torch

from necneo import GreenResult, GroundTable, Program, Result, Run, SavedGreen, design as native
from necneo.api import _simulate
from necneo.design.physical import PerfectGround, SeriesLoad

from . import deck, design, kernels
from .problem import Conditions, Prepared, Sampling, Subdivisions, Wires, checked_subdivisions

__all__ = ["NEC2", "Galerkin", "PerfectGround", "SeriesLoad"]


class Solver(ABC):
    __slots__ = ()
    name: str
    _requires_uniform_radius = False
    _nec2_controls = False

    @abstractmethod
    def prepare(
        self,
        wires: Wires,
        sampling: Sampling,
        frequency_hz: float | torch.Tensor,
        *,
        conditions: Conditions = Conditions(),
    ) -> Prepared:
        """Internal boundary for the wire experiment."""

    def _use_installed(self, subdivisions):
        return False

    def solve(
        self,
        wires: Mapping[str, native.Wire],
        source: native.Voltage,
        *,
        frequency_hz,
        ground: native.Soil | PerfectGround | None = None,
        loads: Iterable[SeriesLoad] = (),
        mesh: native.Mesh | None = None,
        max_length_m=None,
        subdivisions: Subdivisions = 1,
    ) -> native.Solution:
        """Solve a physical wire layout. Hold the selected numerical cuts fixed."""
        subdivisions = checked_subdivisions(subdivisions)
        loads = tuple(loads)
        options = dict(
            frequency_hz=frequency_hz, ground=ground, mesh=mesh, max_length_m=max_length_m
        )
        if (
            self._use_installed(subdivisions)
            and not loads
            and not isinstance(ground, PerfectGround)
        ):
            return design.installed(self.name, subdivisions, wires, source, **options)
        return design.solve(self, wires, source, subdivisions=subdivisions, loads=loads, **options)

    def execute(
        self,
        program: Program,
        *,
        ground_table: GroundTable | None = None,
        subdivisions: Subdivisions = 1,
    ) -> Iterator[Result | GreenResult]:
        """Execute one already parsed program. Numerical state is local to this iterator."""
        return deck.execute(self, program, ground_table, checked_subdivisions(subdivisions))

    def simulate(
        self,
        data: bytes | str,
        *,
        dialect: str = "free",
        layout: str | None = None,
        ground_table: GroundTable | None = None,
        green: SavedGreen | None = None,
        subdivisions: Subdivisions = 1,
    ) -> Run:
        """Interpret an ordered deck and collect its results and lazy output products."""
        subdivisions = checked_subdivisions(subdivisions)
        if green is not None and not self._use_installed(subdivisions):
            raise ValueError("wire experiment cannot import NEC-2 factors")
        return _simulate(
            data,
            partial(self.execute, subdivisions=subdivisions),
            dialect,
            layout,
            ground_table,
            green,
            solver=self.name,
            subdivisions=subdivisions,
        )


class NEC2(Solver):
    """Use the installed historical calculation on the supplied cuts."""

    __slots__ = ()
    name = "nec2"
    _nec2_controls = True

    def _use_installed(self, subdivisions):
        return max(subdivisions) == 1 if isinstance(subdivisions, tuple) else subdivisions == 1

    def prepare(self, wires, sampling, frequency_hz, *, conditions=Conditions()):
        return kernels.Collocation(wires, sampling, frequency_hz, conditions=conditions)


class Galerkin(Solver):
    """The integrated-testing control with NEC wire functions and the reduced kernel."""

    __slots__ = ()
    name = "galerkin"
    _requires_uniform_radius = True

    def prepare(self, wires, sampling, frequency_hz, *, conditions=Conditions()):
        return kernels.Integrated(wires, sampling, frequency_hz, conditions=conditions)
