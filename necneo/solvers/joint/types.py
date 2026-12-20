"""Surface and drive conventions for a single-frequency reference calculation.

Distances are metres. Peak phasors use exp(+j omega t). Normals on a solid
point outwards. On a metal sheet no current flows across a free edge.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np
import torch

if TYPE_CHECKING:
    from .round import RoundTube

ETA = 376.73
K_PER_HZ = 6.283185308 / 299.8e6


def _shape(value, name, *, depth=2):
    """Inspect small input dimensions before copying an expanded tensor.

    In particular a sequence can contain live scalar tensors or broadcast
    arrays. Converting it first can detach gradients or allocate the entire
    batch before the dense-solve budget has been checked.
    """
    if isinstance(value, (list, tuple)):
        if not depth:
            raise ValueError(f"too many dimensions in {name}")
        if not value:
            return (0,)
        shapes = (_shape(v, name, depth=depth - 1) for v in value)
        inner = next(shapes)
        if any(s != inner for s in shapes):
            raise ValueError(f"inconsistent dimensions in {name}")
        return (len(value), *inner)
    if isinstance(value, (torch.Tensor, np.ndarray)):
        return tuple(value.shape)
    return np.shape(value)


def _tensor(value, name, *, real=False):
    """Copy input values without detaching live scalars in Python sequences.

    A user can take an optimizer step and still sample the previous solution.
    In particular, a saved shift must stay in sync with the solved currents.
    """
    dtype = torch.float64 if real else torch.complex128
    if isinstance(value, torch.Tensor):
        if value.device.type != "cpu" or value.layout != torch.strided:
            raise ValueError(f"{name} requires dense CPU tensors")
        if value.is_quantized or value.dtype == torch.bool or (real and value.is_complex()):
            raise ValueError(f"invalid numeric type for {name}")
        return value.to(dtype, copy=True)
    if isinstance(value, (tuple, list)) and value:
        parts = [_tensor(t, name, real=real) for t in value]
        if any(p.shape != parts[0].shape for p in parts[1:]):
            raise ValueError(f"inconsistent dimensions in {name}")
        return torch.stack(parts)
    a = np.asarray(value)
    if a.dtype.kind not in ("fiu" if real else "fiuc"):
        raise ValueError(f"invalid numeric type for {name}")
    return torch.tensor(a.copy(), dtype=dtype, device="cpu")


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
