"""Surface and drive conventions for a single-frequency reference calculation.

Distances are metres. Peak phasors use exp(+j omega t). Normals on a solid
point outwards. On a metal sheet no current flows across a free edge.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import torch

from .._conventions import ETA as ETA, K_PER_HZ as K_PER_HZ, _shape as _shape, _tensor as _tensor

if TYPE_CHECKING:
    from .round import RoundTube


@dataclass(frozen=True, eq=False)
class Surface:
    """Fixed triangular mesh in local coordinates.

    At triangle t opposite vertex a the local flux is sign(label) times
    edge coefficient abs(label)-1, or zero at a free edge. Edge coefficients
    are amperes. The local shape is (r - vertex[a]) / (2 * area).
    """

    points: np.ndarray  # float64 (V, 3)
    triangles: np.ndarray  # int64 (F, 3)
    mapping: np.ndarray  # int32 signed one-based (F, 3)

    @property
    def n(self) -> int:
        return int(np.abs(self.mapping).max(initial=0))

    @property
    def xyz(self) -> np.ndarray:
        return np.ascontiguousarray(self.points[self.triangles], dtype=np.float64)


@dataclass(frozen=True, eq=False)
class Port:
    """Unit-voltage field on one conductor, in real V/m per peak volt.

    On triangles provide (faces, 3) Cartesian components. On a round
    tube provide one axial voltage gradient per panel along the path.
    """

    surface: Surface | RoundTube
    drive: np.ndarray


@dataclass(frozen=True, eq=False)
class Currents:
    """Solved current coefficients in the fixed axes of one rigid body."""

    surface: Surface | RoundTube
    shift: torch.Tensor  # float64 (3,), translation in metres
    j: torch.Tensor  # complex128 (n,), electric
    m: torch.Tensor | None = None  # complex128 (n,), magnetic divided by ETA
    jacket_radius: float | None = None  # fixed boundary for sampling exterior fields
