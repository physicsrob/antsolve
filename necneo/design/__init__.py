"""Build a physical wire layout, fix its cuts and solve it with PyTorch."""

from ..kernels.domain import MeshContactError
from .mesh import Mesh, mesh_for
from .physical import Point, Soil, Voltage, Wire, wire
from .solver import Solution, solve

__all__ = [
    "Mesh",
    "MeshContactError",
    "Point",
    "Soil",
    "Solution",
    "Voltage",
    "Wire",
    "mesh_for",
    "solve",
    "wire",
]
