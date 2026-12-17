"""NEC-2 antenna simulations in PyTorch. See docs/backend.md for the supported subset."""

from dataclasses import dataclass
from functools import cached_property
from time import process_time
from types import MappingProxyType
from typing import Mapping

from .backend import GreenResult, Observation, Port, Result, Solution, execute
from .coupling import Coupling
from .kernels.incident import PlaneWave
from .kernels.somnec import GroundTable, read_grid
from .model import Model, Wire
from .networks import Asymmetry
from .ngf import SavedGreen, filename, read_green
from .plots import plot_artifacts
from .summaries import ImpedanceSweep, ReceivingPattern
from .surfaces import Patch
from .pattern import Pattern
from .program import DeckError, Program, Unsupported, parse_program
from .writer import LAYOUTS, records

__all__ = [
    "Asymmetry",
    "Coupling",
    "DeckError",
    "GroundTable",
    "GreenResult",
    "ImpedanceSweep",
    "Model",
    "Observation",
    "Patch",
    "Pattern",
    "PlaneWave",
    "Port",
    "Program",
    "ReceivingPattern",
    "Result",
    "Run",
    "SavedGreen",
    "Solution",
    "Unsupported",
    "Wire",
    "execute",
    "parse_program",
    "read_grid",
    "read_green",
    "simulate",
]


@dataclass(frozen=True)
class Run:
    """A completed simulation. Printing never triggers another solve."""

    program: Program
    actions: tuple[Result | GreenResult, ...]
    layout: str
    cpu_seconds: float

    @cached_property
    def results(self) -> tuple[Result, ...]:
        """Drive and observation results. WG actions never invent a feed."""
        return tuple(r for r in self.actions if isinstance(r, Result))

    @cached_property
    def saves(self) -> tuple[GreenResult, ...]:
        return tuple(r for r in self.actions if isinstance(r, GreenResult))

    @cached_property
    def artifacts(self) -> Mapping[str, bytes]:
        """Final named file contents. Python simulations do no file I/O."""
        files = plot_artifacts(self.program, self.results)
        if self.saves:
            files[filename(self.program.dialect)] = self.saves[-1].file.to_bytes()
        return MappingProxyType(files)

    def render(self, *, layout: str | None = None) -> str:
        """Render in the selected output layout, independent of the input dialect."""
        target = self.layout if layout is None else layout
        return "\n".join(records(self.program, self.actions, target, self.cpu_seconds)) + "\n"

    @cached_property
    def listing(self) -> str:
        """NEC-2 report with LF line endings, formatted once on first access."""
        return self.render()


def simulate(
    data: bytes | str,
    *,
    dialect: str = "free",
    layout: str | None = None,
    ground_table: GroundTable | None = None,
    green: SavedGreen | None = None,
) -> Run:
    """Parse and solve an entire deck in CPU float64/complex128.

    The free-field input defaults to NEC2DX output (nec2d). For the reconstructed
    1981 reader, choose fixed-bz. Its default report layout is nec1981.
    GN 2 generates one table for the program unless an explicit native
    table is supplied via read_grid().
    Pass green=read_green(data) to start a GF job from an existing file.
    A WG in the same program supplies its own file to later jobs.
    """
    if layout is None:
        layout = "nec1981" if dialect == "fixed-bz" else "nec2d"
    if layout not in LAYOUTS:
        raise ValueError(f"Unknown NEC-2 report layout {layout!r}")
    started = process_time()
    program = parse_program(data, dialect=dialect, green=green)
    results = tuple(execute(program, ground_table=ground_table))
    return Run(program, results, layout, process_time() - started)
