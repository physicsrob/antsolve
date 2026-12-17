"""Complete-deck API and read-only output products."""

from dataclasses import dataclass
from functools import cached_property
from time import process_time
from types import MappingProxyType
from typing import Mapping

from .arrays import restore_snapshots
from .backend import execute
from .kernels.somnec import GroundTable
from .ngf import SavedGreen
from .products import collect
from .program import parse_program
from .requests import Program
from .results import GreenResult, Result, checked_actions
from .writer import records, report_layout


@dataclass(frozen=True)
class Run:
    """A completed simulation. Printing never triggers another solve.

    Pickling a Run preserves its read-only host arrays and any report or
    files already produced. Unrequested outputs remain lazy in the receiver.
    """

    program: Program
    actions: tuple[Result | GreenResult, ...]
    layout: str
    cpu_seconds: float

    def __post_init__(self):
        # Validate completed runs before exposing any results, even when
        # the caller never requests a listing or side file.
        verified = checked_actions(self.program, self.actions)
        if not isinstance(self.actions, tuple):
            object.__setattr__(self, "actions", tuple(verified))
            return
        for _ in verified:
            pass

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
        return MappingProxyType(collect(self.program, self.actions))

    def render(self, *, layout: str | None = None) -> str:
        """Render in the selected output layout, independent of the input dialect."""
        target = self.layout if layout is None else layout
        return "\n".join(records(self.program, self.actions, target, self.cpu_seconds)) + "\n"

    @cached_property
    def listing(self) -> str:
        """NEC-2 report with LF line endings, formatted once on first access."""
        return self.render()

    def __reduce__(self):
        # Preserve a rendered report (its timing includes rendering itself)
        # and file bytes without forcing either product or sending a proxy.
        files = self.__dict__.get("artifacts")
        return self._restore, (
            self.program,
            self.actions,
            self.layout,
            self.cpu_seconds,
            self.__dict__.get("listing"),
            dict(files) if files is not None else None,
        )

    @classmethod
    def _restore(cls, program, actions, layout, cpu_seconds, listing, files):
        for action in actions:
            if isinstance(action, Result):
                restore_snapshots(action.solution, action.solution.geometry)
                for observation in action.observations:
                    restore_snapshots(observation, observation.pattern)
        run = cls(program, actions, layout, cpu_seconds)
        if listing is not None:
            run.__dict__["listing"] = listing
        if files is not None:
            run.__dict__["artifacts"] = MappingProxyType(files)
        return run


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
    GN 2 generates a table unless supplied via read_grid(). A saved
    GF structure can replace it with an embedded table for later jobs.
    Pass green=read_green(data) to start a GF job from an existing file.
    A WG in the same program supplies its own file to later jobs.
    """
    layout = report_layout(dialect, layout)
    started = process_time()
    program = parse_program(data, dialect=dialect, green=green)
    results = tuple(execute(program, ground_table=ground_table))
    return Run(program, results, layout, process_time() - started)
