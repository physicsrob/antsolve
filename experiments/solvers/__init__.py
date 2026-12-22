"""Study scripts for the two installed solvers. Retain the original study imports."""

from antsolve import NEC2, Galerkin
from antsolve.design.physical import PerfectGround, SeriesLoad
from antsolve.solvers.api import Solver as Solver

__all__ = ["NEC2", "Galerkin", "PerfectGround", "SeriesLoad"]
