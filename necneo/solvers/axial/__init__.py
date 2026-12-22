"""Straight, rotationally symmetric PEC dipoles and monopoles in air.

Specify the source distribution independently of the insulating sleeve.
Lengths are in metres. Geometry and frequency are fixed for derivatives.
"""

from dataclasses import dataclass

import torch


@dataclass(frozen=True, slots=True)
class CoaxialFeed:
    """Lossless coax opening in the ground at z=0, below a vertical rod.

    The pin and the inner face of the outer conductor have radii
    pin_radius and wall_radius in metres. The line dielectric ends at
    the aperture. The pin projects pin_height metres above the aperture
    before joining the flat rod base. Positive reference_distance moves
    the TEM voltage and current plane down the coax toward the generator.
    """

    pin_radius: float
    wall_radius: float
    epsilon_r: float = 1.0
    pin_height: float = 0.0
    reference_distance: float = 0.0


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
    """One homogeneous, concentric dielectric layer.

    A routed RoundTube uses outer_radius and epsilon_r. The jacket runs
    along the entire path, including the driven span, flush at both ends.
    On an axial dipole the additional parameters allow partial coverage.
    Cover start <= |z| <= end, measured from the dipole centre. Defaults
    cover all the metal up to each tip and leave a physical gap open.
    For a short collar spanning the gap, give start=0 and the half-length
    as end. The default inner radius is the conductor radius. Negative
    imaginary relative permittivity represents passive loss.
    """

    outer_radius: float | torch.Tensor
    epsilon_r: complex | torch.Tensor
    start: float | None = None
    end: float | None = None
    inner_radius: float | None = None


__all__ = ["AirGap", "CoaxialFeed", "Jacket", "VoltageSpan"]
