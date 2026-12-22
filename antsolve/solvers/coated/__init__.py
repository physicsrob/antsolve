"""Cross sections of separately insulated round wires in air.

Pass two RoundConductor objects to DefaultSolver.line_parameters. The
differential approximation describes an infinite uniform line.
"""

from ._section import LineSection, RoundConductor

__all__ = ["LineSection", "RoundConductor"]
