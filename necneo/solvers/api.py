"""Choose a numerical method for either a program or a live physical design."""

from abc import ABC, abstractmethod
from collections.abc import Iterable, Iterator, Mapping
from functools import partial

import torch

from .. import design as native
from ..api import Run, _simulate
from ..design.physical import PerfectGround, SeriesLoad
from ..kernels.somnec import GroundTable
from ..ngf import SavedGreen
from ..requests import Program
from ..results import GreenResult, Result
from . import checkpoint, deck, design, kernels
from .problem import (
    Conditions,
    Prepared,
    Sampling,
    Subdivisions,
    Wires,
    checked_subdivisions,
)


class Solver(ABC):
    __slots__ = ()
    name: str
    _default_cutoff: float | None = None

    @abstractmethod
    def prepare(
        self,
        wires: Wires,
        sampling: Sampling,
        frequency_hz: float | torch.Tensor,
        *,
        conditions: Conditions = Conditions(),
        reuse=None,
        retain=False,
    ) -> Prepared:
        """Internal boundary for preparing one wire operator."""

    def _native_factors(self, subdivisions: Subdivisions) -> bool:
        """Can these cuts use the historical NEC-2 file and operator?"""
        return False

    def _use_installed(self, subdivisions: Subdivisions) -> bool:
        """A replay can force the common adapter while retaining native files."""
        return self._native_factors(subdivisions)

    def read_green(self, data: bytes, *, dialect: str | None = None) -> SavedGreen:
        """Read saved factors for this method. Mesh compatibility is checked on GF."""
        saved = checkpoint.read_green(data, dialect=dialect)
        checkpoint.check_method(self.name, saved)
        return saved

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
        return design.solve(
            self,
            wires,
            source,
            frequency_hz=frequency_hz,
            ground=ground,
            mesh=mesh,
            max_length_m=max_length_m,
            subdivisions=checked_subdivisions(subdivisions),
            loads=tuple(loads),
        )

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
        if green is not None:
            checkpoint.check_method(self.name, green)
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
    """Use historical NEC-2 on the input cuts, or collocation on explicit subdivisions."""

    __slots__ = ()
    name = "nec2"
    _default_cutoff = kernels.NEC2_CUTOFF

    def _native_factors(self, subdivisions: Subdivisions) -> bool:
        return max(subdivisions) == 1 if isinstance(subdivisions, tuple) else subdivisions == 1

    def prepare(
        self, wires, sampling, frequency_hz, *, conditions=Conditions(), reuse=None, retain=False
    ):
        return kernels.Collocation(
            wires, sampling, frequency_hz, conditions=conditions, reuse=reuse, retain=retain
        )


class Galerkin(Solver):
    """Experimental Galerkin testing with sinusoidal wire currents."""

    __slots__ = ()
    name = "galerkin"

    def prepare(
        self, wires, sampling, frequency_hz, *, conditions=Conditions(), reuse=None, retain=False
    ):
        return kernels.Integrated(
            wires, sampling, frequency_hz, conditions=conditions, reuse=reuse, retain=retain
        )
