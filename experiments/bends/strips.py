"""Subdivide the faces of the same octagon and predict changes from a 2D control."""

import argparse
from dataclasses import replace
from math import exp, log, pi
from pathlib import Path
import sys

import numpy as np

from . import faceted_line, geometry, radius, rwg, surface, tables


def static(n, strips, order=24):
    """Equipotential in the mean on each strip. Return radius and side charge fractions."""
    v = np.exp(2j * pi * np.arange(n) / n)
    u = np.arange(strips) / strips
    starts = (v[:, None] + (np.roll(v, -1) - v)[:, None] * u).ravel()
    step = np.roll(starts, -1) - starts
    t, w = np.polynomial.legendre.leggauss(order)
    t, w = (t + 1) / 2, w / 2
    points = starts[:, None] + step[:, None] * t
    # Average log distance over every pair of intervals. By rotational
    # symmetry the test interval only needs to visit the first side.
    g = np.zeros((strips, strips))
    count = n * strips
    for i in range(strips):
        for j in range(count):
            if i == j:
                entry = log(abs(step[i])) - 1.5
            elif (i - j) % count in (1, count - 1):
                # Two equal lengths emanate from a corner, possibly collinear.
                # Split at the diagonal. The integral of the log of the
                # larger parameter over the two triangles is -1/2.
                entry = -0.5 + w @ np.log(abs(step[i] + t * step[j]))
            else:
                entry = w @ np.log(abs(points[i, :, None] - points[j, None, :])) @ w
            g[i, j % strips] += entry / n
    # g @ weights gives the mean log potential everywhere on one side.
    matrix = np.empty((strips + 1, strips + 1))
    matrix[:-1, :-1], matrix[:-1, -1] = g, -1.0
    matrix[-1, :-1], matrix[-1, -1] = 1.0, 0.0
    x = np.linalg.solve(matrix, np.r_[np.zeros(strips), 1.0])
    return exp(x[-1]), x[:-1]


def study(threads):
    sides = 8
    for q in (1, 2):
        tube = geometry.doublet(q)

        def smooth(scale):
            return surface.solve(
                surface.integrate(replace(tube, a=scale * tube.a), 2, threads=threads)
            ).z

        exact = smooth(radius.capacity(sides))
        for count in range(1, (4 if q == 1 else 3) + 1):
            print("Fixed octagon", q, count, file=sys.stderr, flush=True)
            static_radius, charge = static(sides, count)
            circle = smooth(static_radius)
            shape = faceted_line.mesh(q, sides, strips=count)
            sol = rwg.solve(shape, threads=threads)
            if count == 1:
                base, ref = sol.z, circle
            yield dict(
                level=q,
                sides=sides,
                strips=count,
                edges=sol.unknowns,
                residual=sol.residual,
                r_ohm=sol.z.real,
                x_ohm=sol.z.imag,
                dr_ohm=(sol.z - base).real,
                dx_ohm=(sol.z - base).imag,
                static_mm=static_radius * 1000 * tube.a,
                edge_density_rel=count * charge[0],
                middle_density_rel=count * charge[count // 2],
                circle_r_ohm=circle.real,
                circle_x_ohm=circle.imag,
                predicted_dr_ohm=(circle - ref).real,
                predicted_dx_ohm=(circle - ref).imag,
                capacity_r_ohm=exact.real,
                capacity_x_ohm=exact.imag,
            )


def check_integration(threads):
    """Higher orders for the two competing changes on the first axial grid."""
    for count in (1, 2, 3):
        print("Fixed octagon, higher integration order", count, file=sys.stderr, flush=True)
        mesh = faceted_line.mesh(1, 8, strips=count)
        settings = dict(order=20, degree=6, cutoff=2.5)
        sol = rwg.solve(mesh, threads=threads, **settings)
        yield dict(
            level=1,
            sides=8,
            strips=count,
            **settings,
            edges=sol.unknowns,
            residual=sol.residual,
            r_ohm=sol.z.real,
            x_ohm=sol.z.imag,
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    parser.add_argument("--threads", type=int, default=1)
    parser.add_argument("--integration", action="store_true")
    args = parser.parse_args()
    if args.integration:
        tables.save(args.out, "strip_integration", list(check_integration(args.threads)))
    else:
        tables.save(args.out, "strips", list(study(args.threads)))


if __name__ == "__main__":
    main()
