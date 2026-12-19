"""Select the method once for either NEC-2 programs or physical wire designs."""

from .api import NEC2, Galerkin, Modern

# The deck, design and mesh selection APIs share one stateless method.
# Numerical state belongs to each call.
_default = Modern()
_default_solve = _default.solve

__all__ = ["Modern", "NEC2", "Galerkin"]
