"""Two checkout solvers for NEC decks and differentiable physical wire designs."""

from necneo.design.physical import PerfectGround, SeriesLoad

from .api import Galerkin, NEC2, Solver as Solver

__all__ = ["NEC2", "Galerkin", "PerfectGround", "SeriesLoad"]
