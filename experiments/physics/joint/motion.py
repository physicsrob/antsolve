"""Test translation of a finite dielectric on fixed and freshly placed meshes."""

from argparse import ArgumentParser

import numpy as np

from ..boundary import cube
from ..reflector import model
from ..volume.vie import Cube
from .air import Resolution, STEPS
from .coupling import Metal, Volume, solve
from .evidence import complex_columns, save
from .interpolate import CENTER, ETA, Region, SIDE, grid
from .transmission import Boundary, Sampled, SampledBoundary, test_sources


def _pair(m, r, region, fields, n):
    sampling = Sampled(cube(CENTER, SIDE, n, m.k, order=10), fields, region)
    boundary = SampledBoundary(sampling, 1.0)
    result = solve(r, boundary)
    return boundary, result


def displacement():
    """Compare adjoints with centered differences in a fresh geometry."""
    opts = Resolution(wire=1, plate=8)
    m = opts.assemble()
    metal = Metal(m)
    reg = Region(12)
    fields = model.fields(m, reg.points, order=10)
    b, rb = _pair(m, metal, reg, fields, 4)
    body = Cube(8, SIDE, m.k)
    vol = Volume(body, reg, fields[0], 1.0)
    rv = solve(metal, vol)
    ref = {"boundary": b.gradients(rb)[1], "volume": vol.gradients(rv)[1]}

    def shift(d):
        center = CENTER + np.array([d, 0.0, 0.0])
        solid = cube(center, SIDE, 4, m.k, order=10)
        direct = Boundary(solid, test_sources(solid, m, model.fields, order=10), 1.0)
        box = Region(12, center=tuple(center))
        f = model.electric(m, box.points, order=10)
        moved = Volume(body, box, f, 1.0, center=center)
        return {"boundary": solve(metal, direct).dz, "volume": solve(metal, moved).dz}

    for h in STEPS:
        plus, minus = shift(h), shift(-h)
        for key, expected in ref.items():
            fd = (plus[key] - minus[key]) / (2 * h)
            yield dict(
                method=key,
                step_mm=h * 1e3,
                **complex_columns(plus=plus[key], minus=minus[key], analytic=expected, centered=fd),
                relative=abs(fd / expected - 1.0),
            )


def trace():
    """Sweep ±10 mm, retaining the same smooth metal-field interpolation."""
    m = Resolution().assemble()
    bare, plate = Metal(m.bare()), Metal(m)
    reg = Region(12, width=0.102)
    field = model.electric(m, reg.points, order=9)
    for n in (12, 20):
        cube0 = Cube(n, SIDE, m.k)
        for d in np.arange(-10, 11, 2) if n == 12 else [-10, 0, 10]:
            center = CENTER + np.array([d * 0.001, 0.0, 0.0])
            for key, mi in (("bare", bare), ("plate", plate)):
                v = Volume(cube0, reg, field[:, : len(mi.v)], 1.0, center=center)
                r = solve(mi, v)
                yield dict(
                    metal=key, voxel=n, shift_mm=d, **complex_columns(dZ=r.dz, dx=v.gradients(r)[1])
                )


def reaction():
    """Integrate the actual internal field, without using the surface reaction."""
    m = Resolution().assemble()
    metal = Metal(m)
    region = Region(12)
    fields = model.fields(m, region.points, order=8)
    # A second electric field integration at independent interior Gauss nodes.
    values = []
    for n in (8, 12):
        t, w = np.polynomial.legendre.leggauss(n)
        pts = CENTER + (SIDE / 2) * grid(t, t, t)
        weights = np.prod(grid(w, w, w), axis=1) * (SIDE / 2) ** 3
        e = model.electric(m, pts, order=9)
        values.append((n, pts, weights, (e @ metal.empty).reshape(-1, 3) * metal.z0))
        del e
    for n in (4, 6, 8):
        b, r = _pair(m, metal, region, fields, n)
        dchi = b.gradients(r)[0]
        for order, pts, weights, bare in values:
            total, _ = b.body.potentials(r.state, pts, interior=2.0)
            total *= r.z

            def product(f):
                return -1j * (m.k / ETA) * (weights @ (f * total).sum(axis=1))

            dz, slope = product(bare), product(total)
            yield dict(
                mesh=n,
                order=order,
                **complex_columns(dZ=r.dz, integral=dz, derivative=dchi, integral_derivative=slope),
                response_error=abs(dz / r.dz - 1.0),
                gradient_error=abs(slope / dchi - 1.0),
            )
        del b, r


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    tasks = {"motion": trace, "finite-difference": displacement, "reaction": reaction}
    parser.add_argument("task", choices=tasks)
    name = parser.parse_args().task
    result = list(tasks[name]())
    save(name + ".csv", result)
    print(name, "rows", len(result), result[-1])
