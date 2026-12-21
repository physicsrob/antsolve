"""Straight, symmetric, perfectly conducting dipoles in air.

Specify the source distribution independently of the insulating sleeve.
Lengths are in metres. Geometry and frequency are fixed for derivatives.
"""

from dataclasses import dataclass

import torch


@dataclass(frozen=True, slots=True)
class AirGap:
    """Break between flat rod ends, with uniform impressed axial current.

    width is the distance between the facing disks. source_radius is
    the radius of the circular area carrying current across the gap.
    """

    width: float
    source_radius: float


@dataclass(frozen=True, slots=True)
class VoltageSpan:
    """Voltage applied uniformly over width on one continuous open tube."""

    width: float


@dataclass(frozen=True, slots=True)
class Jacket:
    """One concentric dielectric layer, symmetric about the feed.

    Cover start <= |z| <= end, measured from the dipole centre. Defaults
    cover all the metal up to each tip and leave a physical gap open.
    For a short collar spanning the gap, give start=0 and the half-length
    as end. The default inner radius is the conductor radius. Negative
    imaginary relative permittivity represents passive loss.
    """

    outer_radius: float
    epsilon_r: complex | torch.Tensor
    start: float | None = None
    end: float | None = None
    inner_radius: float | None = None


__all__ = ["AirGap", "Jacket", "VoltageSpan"]
