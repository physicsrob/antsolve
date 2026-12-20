"""Surface and drive conventions for a single-frequency reference calculation.

Distances are metres. Peak phasors use exp(+j omega t). Normals on a solid
point outwards. On a metal sheet no current flows across a free edge.
"""

from dataclasses import dataclass

import numpy as np
import torch

ETA = 376.73
K_PER_HZ = 6.283185308 / 299.8e6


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
    """Unit-voltage drive vector field on the triangles of one conductor."""

    surface: Surface
    drive: np.ndarray  # real float64 (F, 3), V/m for a one volt peak rise


@dataclass(frozen=True, eq=False)
class Currents:
    """One rigid body with solved signed edge currents in physically fixed axes."""

    surface: Surface
    shift: torch.Tensor  # float64 (3,), translation in metres
    j: torch.Tensor  # complex128 (n,), electric
    m: torch.Tensor | None = None  # complex128 (n,), magnetic divided by ETA
