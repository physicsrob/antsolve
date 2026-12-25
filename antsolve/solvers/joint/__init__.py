"""Meshes, conductors and drive regions for Antsolve's surface solve.

Use round_dipole for a circular cylinder, ladder_fed_doublet for a
doublet on a two-wire feeder, or TubePath to route individual turns.
The original dipole builder uses flat facets. A Port
pairs a conductor with its physical unit drive. For a whip on a finite
box, coax_roof builds the connected exterior and coax.solve couples
its ports to an ideal transmission line. Closed surfaces describe
homogeneous bodies. LayeredBox adds internal dielectric interfaces.
"""

from ..axial import Jacket
from . import coax
from ._coverage import align_jacket
from ._subdivide import subdivide_tube
from .bond import BondedRod, bonded_rod
from .composite import LayeredBox
from .doublet import LadderFedDoublet, ladder_fed_doublet
from .junction import TubeAssembly, TubeProfile, tube_hub, welded_tubes
from .layers import GroundLayer, LayeredGround
from .mesh import surface
from .metal import sheet
from .roof import CoaxRoof, coax_roof
from .round import Path as TubePath, RoundTube, current as ring_current, dipole as round_dipole
from .solid import box, cube, sphere
from .tube import dipole
from .types import Port, Surface

__all__ = [
    "BondedRod",
    "CoaxRoof",
    "GroundLayer",
    "Jacket",
    "LadderFedDoublet",
    "LayeredBox",
    "LayeredGround",
    "Port",
    "RoundTube",
    "Surface",
    "TubeAssembly",
    "TubePath",
    "TubeProfile",
    "align_jacket",
    "bonded_rod",
    "box",
    "coax",
    "coax_roof",
    "cube",
    "dipole",
    "ladder_fed_doublet",
    "ring_current",
    "round_dipole",
    "sheet",
    "sphere",
    "subdivide_tube",
    "surface",
    "tube_hub",
    "welded_tubes",
]
