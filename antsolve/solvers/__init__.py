"""Select the method once for either NEC-2 programs or physical wire designs."""

from .api import NEC2, DefaultSolver, Galerkin

# The deck, design and mesh selection APIs share one stateless method.
# Numerical state belongs to each call.
_default = DefaultSolver()
_default_solve = _default.solve

__all__ = ["DefaultSolver", "Galerkin", "NEC2"]
