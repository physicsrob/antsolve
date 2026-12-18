"""Select the method once for either NEC-2 programs or physical wire designs."""

from .api import NEC2, Galerkin

# Keep the two default callers (direct design and mesh selection) on the
# very same stateless method. All numerical state belongs to each call.
_default_solve = NEC2().solve

__all__ = ["NEC2", "Galerkin"]
