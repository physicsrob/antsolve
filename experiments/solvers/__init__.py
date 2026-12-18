"""Study scripts for the two installed solvers. Retain the original study imports."""

from necneo import Galerkin, NEC2
from necneo.design.physical import PerfectGround, SeriesLoad
from necneo.solvers.api import Solver as Solver

__all__ = ["NEC2", "Galerkin", "PerfectGround", "SeriesLoad"]
