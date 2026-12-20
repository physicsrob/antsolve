"""Measure energy passing through a box that encloses the solid and no metal."""

import argparse

from .air import Resolution
from .coupling import Metal, Volume, solve
from .evidence import save
from .interpolate import Region, SIDE, CENTER
from .loaded import LOSSY
from .power import flux, interior, radiation
from .transmission import Sampled, SampledBoundary
from ..boundary import cube
from ..reflector import model
from ..volume.vie import Cube


def measure(metal, block, tag, *, clear=False):
    solution = solve(metal, block)
    total = radiation(block, solution, 12)
    delta = total["radiated_W"] - radiation(block, solution, 9)["radiated_W"]
    if isinstance(block, Volume):
        inside = inside2 = block.watts(solution)
    else:
        inside, inside2 = (interior(block, solution, n) for n in (8, 12))
    # Two enclosures and a refinement of the first. The source quadrature
    # can be varied without changing the relative displacement of the box.
    controls = [(0.054, 14, 10, 2), (0.054, 18, 12, 2), (0.051, 18, 12, 3)]
    if clear:
        controls = [controls[1]]
    for width, face, conductor, cell in controls:
        local = flux(block, solution, half_width=width, face=face, conductor=conductor, cell=cell)
        row = dict(
            method=tag,
            lossless=clear,
            **local,
            **total,
            angular_change_W=delta,
            interior_W=inside2,
            interior_change_W=inside2 - inside,
        )
        print(tag, clear, face, width, row["inward_W"], row["loss_W"], inside2, flush=True)
        yield row


def study():
    r = Resolution()
    m = r.assemble()
    metal = Metal(m)
    region = Region(12)
    fields = model.fields(m, region.points, order=r.field)
    body = Cube(8, SIDE, m.k)
    for chi in (LOSSY, 1.0):
        v = Volume(body, region, fields[0], chi)
        yield from measure(metal, v, "volume8", clear=chi == 1.0)
    sample = Sampled(cube(CENTER, SIDE, 6, m.k, order=10), fields, region)
    for chi in (LOSSY, 1.0):
        b = SampledBoundary(sample, chi)
        yield from measure(metal, b, "boundary6", clear=chi == 1.0)


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    save("energy.csv", list(study()))
