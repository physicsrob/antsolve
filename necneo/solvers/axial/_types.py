"""Internal fixed geometry and meridian field conventions, in SI units."""

from dataclasses import dataclass

import numpy as np
import torch


@dataclass(frozen=True)
class Section:
    """Symmetric straight PEC dipole centered at the origin, along z.

    Positive source_radius gives flat-ended solid rods with a physical
    gap. None gives a voltage span on continuous open metal. One annulus
    covers inner < r < outer and start < |z| < end. Set all four annulus
    parameters to zero for an antenna with no dielectric boundary.
    """

    length: float
    radius: float
    span: float
    source_radius: float | None = None
    inner: float = 0.0
    outer: float = 0.0
    start: float = 0.0
    end: float = 0.0


@dataclass(frozen=True, eq=False)
class Field:
    """Meridian at 1 V peak, exp(+jωt), Q = 2πr H_phi in amperes.

    r and z contain real physical nodal coordinates, including the axis.
    Adjacent unknowns within each element are equispaced. Dipoles have
    a duplicated radius for the inside and outside traces. air_below
    is None for a mirrored dipole, zero for an infinite flange, or the
    depth of vacuum below a finite disk. A disk has two copies of z=0,
    lower then upper. q is complex128, shape (len(r), len(z)).
    Masked-out points in solid metal are zero. air_r and air_z mark the
    outer boundary of ordinary vacuum before complex stretching.
    """

    section: Section
    k: float
    degree: int
    r: np.ndarray
    z: np.ndarray
    air_r: float
    air_z: float
    q: torch.Tensor
    current: torch.Tensor
    heat: torch.Tensor
    residual: float
    air_below: float | None = None
