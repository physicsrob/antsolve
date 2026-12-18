"""Fully triangulated doublet, sharing axial cuts with the swept-sheet fixture."""

import argparse
from dataclasses import replace
from pathlib import Path
import sys

import numpy as np

from . import facets, fields, geometry, rwg, sectors, tables


def mesh(level, sides, *, exchange=0.0, flip=False, vertex_radius=geometry.A, strips=1):
    """Use the same centerline samples and angular frame, with polygonal rings."""
    t = geometry.doublet(level, exchange=exchange)
    sheet = facets._Sheet(level, sides, flip, False)
    # Make each ring once, including the open one at the right tip.
    i = np.r_[np.arange(t.n), t.n - 1]
    position, _, e, f = t.frame(i, np.r_[np.zeros(t.n), 1.0])
    radial = sheet.c * e[:, None, :] + sheet.s * f[:, None, :]
    rings = position[:, None, :] + vertex_radius * radial
    if strips > 1:
        # Subdivide the original planar faces without moving the corners.
        u = np.arange(strips)[None, None, :, None] / strips
        step = np.roll(rings, -1, axis=1) - rings
        rings = (rings[:, :, None, :] + u * step[:, :, None, :]).reshape(t.n + 1, sides * strips, 3)
        sheet.around = sides * strips
    for j in range(t.n):
        sheet.sections.append((rings[j : j + 2], t.drive[j] * t.tangent[j]))
    return replace(sheet.finish(), hz=t.hz)


def midpoint(shape, sol, sides):
    """Sum signed edge currents through the z = 8 m plane in the +z direction."""
    xyz = shape.points[shape.triangles]
    dz = xyz[..., 2] - 8.0
    on_plane = abs(dz) < 1e-12
    face, edge = np.nonzero((dz < -1e-12) & (on_plane.sum(axis=1) == 2)[:, None])
    y = xyz[face, edge, 1]
    if (sum(y > 0), sum(y < 0)) != (sides, sides):
        raise ValueError("expected both complete polygonal cuts")
    flux = sol.outgoing[face, edge]
    return flux.sum() / 2, (np.sign(y) @ flux) / 2


def settings():
    for q in (1, 2):
        for n in (8, 12, 16):
            yield q, n, 12, False, 0
        yield q, 8, 20, False, 0
        yield q, 8 if q == 1 else 12, 12, False, 1
    yield 1, 8, 12, True, 0
    yield 3, 8, 12, False, 0


def study(threads):
    for level, sides, order, flip, exchange in settings():
        print("Faceted doublet", level, sides, order, flip, exchange, file=sys.stderr, flush=True)
        deg, cutoff = (5, 2.0) if order == 12 else (6, 2.5)
        shape = mesh(level, sides, exchange=exchange, flip=flip)
        system = rwg.equation(shape, order=order, degree=deg, cutoff=cutoff, threads=threads)
        for m in (0, 1, 2, "full"):
            sol = (
                rwg.unrestricted(system)
                if m == "full"
                else sectors.constrained(shape, sides, m, system)
            )
            cm, dm = midpoint(shape, sol, sides)
            obs, pattern = rwg.observe(shape, sol)
            if m == 0:
                uniform = sol.z
                reference = pattern
            yield dict(
                level=level,
                sides=sides,
                order=order,
                degree=deg,
                cutoff=cutoff,
                diagonal="flip" if flip else "plain",
                exchange_m=exchange,
                m=m,
                triangles=len(shape.triangles),
                unknowns=sol.unknowns,
                residual=sol.residual,
                r_ohm=sol.z.real,
                x_ohm=sol.z.imag,
                dr_ohm=(sol.z - uniform).real,
                dx_ohm=(sol.z - uniform).imag,
                cm8_real_a=cm.real,
                cm8_imag_a=cm.imag,
                dm8_real_a=dm.real,
                dm8_imag_a=dm.imag,
                **obs,
                **fields.compare_patterns(pattern, reference),
            )
        del system


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    tables.save(args.out, "rwg_line", list(study(args.threads)))


if __name__ == "__main__":
    main()
