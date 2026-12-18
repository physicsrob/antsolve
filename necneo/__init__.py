"""Antenna simulation and design with double-precision PyTorch on the CPU."""

from .api import Run, simulate
from .backend import execute
from .cards import Card, DeckError, Unsupported
from .coupling import Coupling
from .kernels.incident import PlaneWave
from .kernels.somnec import GroundTable, read_grid
from .model import Cliff, Model, Patch, RadialScreen, Wire
from .networks import Asymmetry, Network
from .ngf import SavedGreen, read_green
from .pattern import Pattern
from .program import parse_program
from .requests import Execution, Grid, Program
from .results import GreenResult, Observation, Port, Result, Solution
from .solvers import Galerkin, NEC2
from .summaries import ImpedanceSweep, ReceivingPattern
from .system import wire_plan

__all__ = [
    "Asymmetry",
    "Card",
    "Cliff",
    "Coupling",
    "DeckError",
    "Execution",
    "Galerkin",
    "GreenResult",
    "Grid",
    "GroundTable",
    "ImpedanceSweep",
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
    "execute",
    "parse_program",
    "read_green",
    "read_grid",
    "simulate",
    "wire_plan",
]
