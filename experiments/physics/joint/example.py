"""Solve one dipole beside an 80 mm dielectric cube, with and without a plate.

This is a small research example. Distances are metres. The wire is at x=0,
the plate at x=-0.15, and the drive is 1 V peak. Use a negative imaginary
part of relative permittivity for loss under the exp(+jωt) convention.
"""

import numpy as np

from ..reflector import model
from ..volume.vie import Cube
from .air import Resolution
from .coupling import Metal, Volume, solve
from .interpolate import CENTER, SIDE, Region


def example(epsilon_r=2 - 0.2j):
    antenna = Resolution().assemble()
    cube = Cube(8, SIDE, antenna.k)
    region = Region(10)
    fields = model.electric(antenna, region.points, order=8)

    for name, geometry in (("Dipole", antenna.bare()), ("Dipole and plate", antenna)):
        metal = Metal(geometry)
        incident = fields[:, : len(geometry.v)]
        block = Volume(cube, region, incident, epsilon_r - 1)
        loaded = solve(metal, block)
        slope = block.gradients(loaded)[1] / 1000  # Ω per mm toward the wire
        moved = Volume(cube, region, incident, epsilon_r - 1, center=np.add(CENTER, (0.001, 0, 0)))
        step = solve(metal, moved).dz - loaded.dz
        heat = block.watts(loaded) or 0.0  # Display exact lossless zero without a minus sign.
        print(name)
        print(f"  In air                  {metal.z0:.4f} Ω")
        print(f"  Added by cube           {loaded.dz:.4f} Ω")
        print(f"  Local position slope    {slope:.4f} Ω/mm")
        print(f"  Change over 1 mm        {step:.4f} Ω")
        print(f"  Heat inside the cube    {1e6 * heat:.2f} µW")


if __name__ == "__main__":
    example()
