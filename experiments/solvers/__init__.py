"""Study scripts for the two installed solvers. Retain the original study imports."""

from necneo import NEC2, Galerkin
from necneo.design.physical import PerfectGround, SeriesLoad
from necneo.solvers.api import Solver as Solver

__all__ = ["NEC2", "Galerkin", "PerfectGround", "SeriesLoad"]
