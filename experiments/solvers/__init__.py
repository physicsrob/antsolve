"""Checkout-only solver interface. Existing necneo calls remain unchanged."""

from abc import ABC, abstractmethod
from collections.abc import Iterator, Mapping

import torch

from necneo import GroundTable, Program, SavedGreen, design as native

from . import deck, design, kernels
from .problem import Prepared, Sampling, Subdivisions, Wires, checked_subdivisions

__all__ = ["NEC2", "Galerkin"]


class Solver(ABC):
    __slots__ = ()
    name: str
    _requires_uniform_radius = False

    @abstractmethod
    def prepare(self, wires: Wires, sampling: Sampling, frequency_hz: torch.Tensor) -> Prepared:
        """Internal boundary for the free-space wire experiment."""

    def _use_installed(self, subdivisions):
        return False

    def solve(
        self,
        wires: Mapping[str, native.Wire],
        source: native.Voltage,
        *,
        frequency_hz,
        ground: native.Soil | None = None,
        mesh: native.Mesh | None = None,
        max_length_m=None,
        subdivisions: Subdivisions = 1,
    ) -> design.Solution:
        """Solve a physical wire layout. Hold the selected numerical cuts fixed."""
        subdivisions = checked_subdivisions(subdivisions)
        options = dict(
            frequency_hz=frequency_hz, ground=ground, mesh=mesh, max_length_m=max_length_m
        )
        if self._use_installed(subdivisions):
            return design.installed(self.name, subdivisions, wires, source, **options)
        return design.solve(self, wires, source, subdivisions=subdivisions, **options)

    def execute(
        self,
        program: Program,
        *,
        ground_table: GroundTable | None = None,
        subdivisions: Subdivisions = 1,
    ) -> Iterator[deck.Result | deck.GreenResult]:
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
    ) -> deck.Run:
        """Interpret an ordered deck and collect its results and lazy output products."""
        return deck.simulate(
            self, data, dialect, layout, ground_table, green, checked_subdivisions(subdivisions)
        )


class NEC2(Solver):
    """Use the installed historical calculation on the supplied cuts."""

    __slots__ = ()
    name = "nec2"

    def _use_installed(self, subdivisions):
        return max(subdivisions) == 1 if isinstance(subdivisions, tuple) else subdivisions == 1

    def prepare(self, wires, sampling, frequency_hz):
        return kernels.Collocation(wires, sampling, frequency_hz)


class Galerkin(Solver):
    """The integrated-testing control with NEC wire functions and the reduced kernel."""

    __slots__ = ()
    name = "galerkin"
    _requires_uniform_radius = True

    def prepare(self, wires, sampling, frequency_hz):
        return kernels.Integrated(wires, sampling, frequency_hz)
