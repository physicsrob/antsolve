"""Explain the line's cross-section sensitivity with independent 2D static controls."""

import argparse
from dataclasses import replace
from math import exp, gamma, log, pi, sin
from pathlib import Path
import sys

import numpy as np

from . import faceted_line, geometry, rwg, surface, tables


def capacity(n):
    """Logarithmic capacity of a regular polygon inscribed in a unit circle."""
    return sin(pi / n) * gamma(1 / n) ** 2 / (2 * pi * gamma(2 / n))


def uniform_gmd(n, order=24):
    """Geometric mean distance between two points uniform in polygon perimeter."""
    x, w = np.polynomial.legendre.leggauss(order)
    x, w = (x + 1) / 2, w / 2
    vertex = np.exp((2j * pi / n) * np.arange(n))
    edge = np.roll(vertex, -1) - vertex
    # Fix one edge by symmetry. On the same edge E[log |u-v|] = -3/2.
    total = log(abs(edge[0])) - 1.5
    # On either adjacent edge, divide the unit square at the diagonal,
    # and take the larger distance from the corner as radial variable.
    total += 2 * (-0.5 + w @ np.log(abs(edge[0] + x * edge[1])))
    points = vertex[:, None] + edge[:, None] * x
    for j in range(2, n - 1):
        total += w @ np.log(abs(points[0, :, None] - points[j, None, :])) @ w
    return exp(total / n)


def factors(n):
    return dict(
        vertex=1.0,
        perimeter=np.sinc(1 / n),
        area=np.sqrt(np.sinc(2 / n)),
        uniform=uniform_gmd(n),
        capacity=capacity(n),
    )


def fixed_vertices(directory):
    source = (
        directory if (directory / "rwg_line.csv").exists() else Path(__file__).with_name("evidence")
    )
    return {
        (int(r["exchange_m"]), int(r["sides"])): tables.impedance(r)
        for r in tables.read(source, "rwg_line")
        if r["level"] == "2"
        and r["diagonal"] == "plain"
        and r["m"] == "full"
        and r["order"] == "12"
    }


def study(directory, threads):
    fixed = fixed_vertices(directory)
    for exchange in (0, 1):
        original = geometry.doublet(level=2, exchange=exchange)

        def smooth(ratio):
            tube = replace(original, a=original.a * ratio)
            return surface.solve(surface.integrate(tube, 2, threads=threads)).z

        baseline = smooth(1.0)
        for sides in ((8, 12, 16) if not exchange else (12,)):
            print("Radius comparison", exchange, sides, file=sys.stderr, flush=True)
            start = fixed[exchange, sides]

            def record(method, round_ratio, vertex_ratio, circle, polygon):
                delta = polygon - circle
                return dict(
                    exchange_m=exchange,
                    sides=sides,
                    method=method,
                    circle_mm=round_ratio * original.a * 1000,
                    vertex_mm=vertex_ratio * original.a * 1000,
                    circle_r_ohm=circle.real,
                    circle_x_ohm=circle.imag,
                    polygon_r_ohm=polygon.real,
                    polygon_x_ohm=polygon.imag,
                    dr_ohm=delta.real,
                    dx_ohm=delta.imag,
                    residual_x_fraction=abs(delta.imag / (start - baseline).imag),
                )

            for method, ratio in factors(sides).items():
                circle = baseline if method == "vertex" else smooth(ratio)
                yield record(method, ratio, 1.0, circle, start)
            # Reverse the intervention. Keep the smooth model unchanged
            # and enlarge the polygon according to the same analytic factor.
            scale = 1 / capacity(sides)
            shape = faceted_line.mesh(2, sides, exchange=exchange, vertex_radius=original.a * scale)
            polygon = rwg.solve(shape, threads=threads).z
            yield record("enlarged", 1.0, scale, baseline, polygon)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    p.add_argument("--threads", type=int, default=1)
    args = p.parse_args()
    tables.save(args.out, "radius", list(study(args.out, args.threads)))


if __name__ == "__main__":
    main()
