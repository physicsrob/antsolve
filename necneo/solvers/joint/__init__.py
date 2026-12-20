"""Fixed meshes for Modern's opt-in electromagnetic surface reference.

Build a driven tube with dipole, add separate open metal sheets and an
optional solid, then call Modern().solve_surfaces. Use surface for an
explicit oriented triangle mesh and Port for your own impressed field.
"""

from .mesh import surface
from .metal import sheet
from .solid import cube, sphere
from .tube import dipole
from .types import Port, Surface

__all__ = ["Port", "Surface", "cube", "dipole", "sheet", "sphere", "surface"]
