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
    """One homogeneous, concentric dielectric layer.

    Radii and distances are in metres. The default inner_radius is the
    conductor radius. Increasing it leaves air under the insulation.
    Negative imaginary relative permittivity represents passive loss.

    On a dipole cover start <= |z| <= end measured from the centre.
    By default the jacket covers the entire metal and leaves any physical
    gap open. On a coax-fed monopole measure start and end above the
    flange. They default to pin_height and height.

    On a routed RoundTube use the same two distances along the path
    from its midpoint in either direction. Both cuts must fall on panel
    boundaries. Use joint.align_jacket before preparing the solve to
    insert them. By default the jacket also covers the driven span.
    """

    outer_radius: float | torch.Tensor
    epsilon_r: complex | torch.Tensor
    start: float | None = None
    end: float | None = None
    inner_radius: float | None = None


__all__ = ["AirGap", "Jacket", "VoltageSpan"]
