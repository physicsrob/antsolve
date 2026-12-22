"""Meshes, conductors and drive regions for Modern's surface solve.

Use round_dipole for a circular cylinder or TubePath for a continuous
swept conductor. The original dipole builder uses flat facets. A Port
pairs a conductor with its physical unit drive. Closed surfaces describe
homogeneous bodies. LayeredBox adds internal dielectric interfaces.
"""

from ..axial import Jacket
from ._coverage import align_jacket
from .composite import LayeredBox
from .layers import GroundLayer, LayeredGround
from .mesh import surface
from .metal import sheet
from .round import Path as TubePath, RoundTube, current as ring_current, dipole as round_dipole
from .solid import box, cube, sphere
from .tube import dipole
from .types import Port, Surface

__all__ = [
    "GroundLayer",
    "Jacket",
    "LayeredBox",
    "LayeredGround",
    "Port",
    "RoundTube",
    "Surface",
    "TubePath",
    "align_jacket",
    "box",
    "cube",
    "dipole",
    "ring_current",
    "round_dipole",
    "sheet",
    "sphere",
    "surface",
]
