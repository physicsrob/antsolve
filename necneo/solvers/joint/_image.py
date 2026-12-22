"""PEC wall contact by continuation into a mirror copy in free space.

The full matrix, electric current and field already include the image.
Only the upper drive and outgoing upper hemisphere contribute physical
power. No finite-clearance reflection kernel applies at this contact.
"""

from dataclasses import replace

import numpy as np

from . import fields, mesh, ports, power
from ._earth import Earth
from ._sky import _upper
from .assembly import live
from .bond import BondedRod
from .solve import PowerSplit, SurfaceSolution
from .types import Port


def excitation(regions, surface):
    """Test each terminal above z=0 alone, excite both it and its image."""
    xyz = surface.xyz
    n = len(xyz) // 2
    if (
        not all(isinstance(p, BondedRod) and p.grounded for p in regions)
        or xyz[:n, :, 2].min() != 0
        or not np.array_equal(xyz[n:], xyz[:n, ::-1] * [1, 1, -1])
    ):
        raise ValueError("grounded ports require a common box and its matching image")
    physical, both = [], []
    for p in regions:
        d = mesh.coordinates(p.drive, name="drive").copy()
        if d.shape != surface.triangles.shape or d[n:].any():
            raise ValueError("grounded box drives must be on the physical side alone")
        physical.append(Port(surface, d))
        # For PEC the horizontal electric field is odd and vertical even.
        full = np.concatenate((d[:n], d[:n] * [-1, -1, 1]))
        both.append(replace(physical[-1], drive=full))
    owners = (0,) * len(regions)
    return ports.drives(both, owners, (surface,)), ports.drives(physical, owners, (surface,))


class ImagePlane(Earth):
    def validate(self, bodies, k, shifts):
        if live(shifts) or shifts[0][2] != 0:
            raise ValueError("a grounded box permits only fixed horizontal translations")

    def apply(self, direct, bodies, k, shifts):
        return direct

    def near(self, currents, k, points):
        obs = fields._vector(points, "points", batch=True)
        if (obs[:, 2] <= 0).any():
            raise ValueError("ground observations must be above z=0")
        return fields.near(currents, k, obs)


class ImageSolution(SurfaceSolution):
    def far_field(self, directions):
        n = fields._vector(directions, "directions", batch=True, unit=True)
        _upper(n)
        return fields.far(self.currents, self.k, n)

    def radiated_power(self, *, order=16):
        return power.radiated(self.currents, self.k, order=order, upper=True)

    def power_split(self, *, order=16):
        sky = self.radiated_power(order=order)
        return PowerSplit(sky, sky * 0, sky * 0)
