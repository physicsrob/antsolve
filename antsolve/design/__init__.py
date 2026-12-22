"""Build a physical wire layout, fix its cuts and solve it with PyTorch."""

from ..kernels.domain import MeshContactError
from .mesh import Mesh, mesh_for
from .physical import PerfectGround, Point, SeriesLoad, Soil, Voltage, Wire, wire
from .solver import Solution
from ..solvers import _default_solve as solve
from .selection import MeshStudy, StabilityWarning, optimize_mesh

__all__ = [
    "Mesh",
    "MeshContactError",
    "MeshStudy",
    "PerfectGround",
    "Point",
    "SeriesLoad",
    "Soil",
    "Solution",
    "StabilityWarning",
    "Voltage",
    "Wire",
    "mesh_for",
    "optimize_mesh",
    "solve",
    "wire",
]
