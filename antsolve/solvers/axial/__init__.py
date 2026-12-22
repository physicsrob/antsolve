"""Straight, rotationally symmetric PEC dipoles and monopoles in air.

Specify the source distribution independently of the insulating sleeve.
Lengths are in metres. Geometry and frequency are fixed for derivatives.
"""

from dataclasses import dataclass, field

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

    Radii and distances are in metres. The default inner_radius is the
    conductor radius. Increasing it leaves air under the insulation.
    Negative imaginary relative permittivity represents passive loss.

    On a dipole cover start <= |z| <= end measured from the centre.
    By default the jacket covers the entire metal and leaves any physical
    gap open. On a coax-fed monopole measure start and end above the
    flange. They default to pin_height and height.

    On a routed RoundTube use the same two distances along the path
    from its midpoint in either direction. Alternatively, give intervals
    as ordered (from, to) pairs of arclengths measured from the first
    ring. All cuts must fall on panel boundaries. Use joint.align_jacket
    before preparing the solve to insert them. By default the jacket also
    covers the driven span.
    """

    outer_radius: float | torch.Tensor
    epsilon_r: complex | torch.Tensor
    start: float | None = None
    end: float | None = None
    inner_radius: float | None = None
    intervals: tuple[tuple[float, float], ...] | None = field(default=None, kw_only=True)


__all__ = ["AirGap", "CoaxialFeed", "Jacket", "VoltageSpan"]
