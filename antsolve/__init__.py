"""Antenna simulation and design with double-precision PyTorch on the CPU."""

import warnings as _warnings

from . import design as design
from ._version import __version__ as __version__
from .api import Run
from . import compat as compat
from .cards import Card, DeckError, Unsupported
from .coupling import Coupling
from .kernels.incident import PlaneWave
from .kernels.somnec import GroundTable, read_grid
from .model import Cliff, Model, Patch, RadialScreen, Wire
from .networks import Asymmetry, Network
from .ngf import SavedGreen
from .pattern import Pattern
from .program import parse_program
from .requests import Execution, Grid, Program
from .results import GreenResult, Observation, Port, Result, Solution
from .solvers import NEC2, DefaultSolver, Galerkin, _default, diagnostics
from .summaries import ImpedanceSweep, ReceivingPattern
from .solvers.accuracy import AccuracyWarning
from .solvers.resources import MatrixSizeWarning
from .kernels import Plan as _Plan

simulate = _default.simulate
execute = _default.execute
read_green = _default.read_green


def wire_plan(
    program: Program, *, index: int | None = None, ground_table: GroundTable | None = None
) -> _Plan:
    """Deprecated compatibility entry point for a low-level NEC-2 wire plan."""
    _warnings.warn(
        "wire_plan constructs a NEC-2 kernel plan. Use antsolve.compat.wire_plan for this "
        "historical API or antsolve.execute for the default solver.",
        DeprecationWarning,
        stacklevel=2,
    )
    return compat.wire_plan(program, index=index, ground_table=ground_table)


__all__ = [
    "AccuracyWarning",
    "Asymmetry",
    "Card",
    "Cliff",
    "Coupling",
    "DeckError",
    "DefaultSolver",
    "Execution",
    "Galerkin",
    "GreenResult",
    "Grid",
    "GroundTable",
    "ImpedanceSweep",
    "MatrixSizeWarning",
    "Model",
    "NEC2",
    "Network",
    "Observation",
    "Patch",
    "Pattern",
    "PlaneWave",
    "Port",
    "Program",
    "RadialScreen",
    "ReceivingPattern",
    "Result",
    "Run",
    "SavedGreen",
    "Solution",
    "Unsupported",
    "Wire",
    "compat",
    "diagnostics",
    "execute",
    "parse_program",
    "read_green",
    "read_grid",
    "simulate",
    "wire_plan",
]
