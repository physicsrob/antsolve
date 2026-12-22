"""Local power and PEC boundary checks for the 10 cm spacing doublet in free space."""

import argparse
import csv
from dataclasses import replace
from functools import cache
from math import ceil
import sys

import numpy as np

from antsolve.kernels import Plan, fields

from .ladder import doublet, far_power


def refined(level):
    """Halve the segment touching each bend. Leave the 1 V bridge intact."""
    base = doublet(10, 14)
    if not level:
        return base
    pieces = []
    # Distances in metres from a bend for level 2 are 0, 0.25, 0.5, 1.
    cuts = [0, *(2.0**k for k in range(-level, 0)), 1]
    for wire in base.wires[:-1]:
        # Each original segment is 1 m long. The feeders have bends at both ends.
        end = cuts if wire.tag in (3, 4) else [0]
        bounds = [*cuts, *(wire.n - d for d in reversed(end))]
        start = np.asarray(wire.a)
        step = (np.asarray(wire.b) - start) / wire.n
        points = [tuple((start + d * step).tolist()) for d in bounds]
        for i, (a, b) in enumerate(zip(points, points[1:])):
            count = wire.n - 1 - end[-1] if i == len(cuts) - 1 else 1
            pieces.append(replace(wire, n=count, a=a, b=b))
    return replace(base, wires=(*pieces, base.wires[-1]))


def gaussian(n, a, b):
    t, w = np.polynomial.legendre.leggauss(n)
    return (a + b) / 2 + t * ((b - a) / 2), w * ((b - a) / 2)


def plain(bounds, order):
    """Break long faces into panels of at most one metre per side."""

    def panels(a, b):
        edges = np.linspace(a, b, ceil(b - a) + 1)
        return np.hstack([gaussian(order, low, high) for low, high in zip(edges, edges[1:])])

    (x, wx), (y, wy) = [panels(*edge) for edge in bounds]
    yield np.array(np.meshgrid(x, y, indexing="ij")).reshape(2, -1).T, np.outer(wx, wy).ravel()


def pierced(bounds, center, radius, order):
    """An exterior face around one PEC crossing. No interior power flux.

    Integrate in angle and log radius to resolve the fields near the conductor.
    Each of the four sectors ends on a single edge of the rectangle.
    """
    (a, b), (c, d) = bounds
    x, y = center
    corners = np.array([(a, c), (b, c), (b, d), (a, d), (a, c)]) - center
    angles = np.unwrap(np.arctan2(corners[:, 1], corners[:, 0]))
    t, wt = gaussian(order, 0, 1)
    for k, (lower, upper) in enumerate(zip(angles, angles[1:])):
        # The edge between conductors subtends almost a half circle.
        theta, w = gaussian(2 * order if upper - lower > 2 else order, lower, upper)
        direction = np.array([np.cos(theta), np.sin(theta)])
        limit = (c - y, b - x, d - y, a - x)[k] / direction[1 - k % 2]
        span = np.log(limit / radius)
        rho = radius * np.exp(np.outer(t, span))
        points = center + (direction[:, None, :] * rho).reshape(2, -1).T
        yield points, (rho**2 * np.outer(wt, span * w)).ravel()


def fluxes(plan, g, abc, order, half=0.5):
    """Outward microwatts through the junction, source, feeder and two arms."""
    bridge = plan.m.wires[-1]
    left, right = bridge.a[1], bridge.b[1]
    height = plan.m.wires[0].a[2]
    bottom = bridge.a[2]

    def integrate(axis, value, samples):
        flux = 0.0
        for coords, weights in samples:
            points = np.insert(coords, axis, value, axis=1)
            for i in range(0, len(points), 256):
                group = slice(i, i + 256)
                e, h = fields(g, abc, points[group], plan=plan)
                power = 0.5 * np.cross(e, h.conj()).real
                flux += weights[group] @ power[:, axis]
        return 1e6 * flux

    @cache
    def face(axis, value, bounds, cut):
        if cut == "pair":
            return sum(
                integrate(axis, value, pierced((bounds[0], side), (0, y), bridge.radius, order))
                for side, y in (((-half, 0), left), ((0, half), right))
            )
        if cut == "arm":
            y = left if value < 0 else right
            return integrate(axis, value, pierced(bounds, (y, height), bridge.radius, order))
        return integrate(axis, value, plain(bounds, order))

    def box(edges, cuts):
        # A shared face has the same samples with opposite outward normals.
        total = 0.0
        for axis, interval in enumerate(edges):
            bounds = edges[:axis] + edges[axis + 1 :]
            for sign, value in zip((-1, 1), interval):
                total += sign * face(axis, value, bounds, cuts.get((axis, sign)))
        return total

    width = (-half, half)
    top = (height - half, height + half)
    base = (bottom - half, bottom + half)
    junction = box((width, width, top), {(0, -1): "arm", (0, 1): "arm", (2, -1): "pair"})
    source = box((width, width, base), {(2, 1): "pair"})
    line = box((width, width, (base[1], top[0])), {(2, -1): "pair", (2, 1): "pair"})
    arms = box(((-10 - half, -half), width, top), {(0, 1): "arm"})
    arms += box(((half, 10 + half), width, top), {(0, -1): "arm"})
    return junction, source, line, arms


def surface(writer):
    """Test both tangent directions at fixed points on the nominal cylinders."""
    writer.writerow(
        "level wire outward_offset_m axial_V_m circumferential_V_m outward_W_m2".split()
    )
    for level in range(5):
        plan = Plan(refined(level))
        g = plan.geometry()
        abc = plan.solve(g)[-1]
        # The arm points along +x with normal +z. The line points along +z
        # with normal +x. In both cases y is the other tangent direction.
        for offset in (1e-6, 1e-8, 0.0):
            r = plan.m.wires[-1].radius + offset
            points = [(0.2, 0.05, 15 + r), (r, 0.05, 8.25)]
            e, h = fields(g, abc, points, plan=plan)
            power = 0.5 * np.cross(e, h.conj()).real
            for i, (name, axis, normal) in enumerate((("arm", 0, 2), ("line", 2, 0))):
                values = (abs(e[i, axis]), abs(e[i, 1]), power[i, normal])
                writer.writerow([level, name, offset, *(f"{v:.9g}" for v in values)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--surface", action="store_true", help="Sample the PEC boundary")
    writer = csv.writer(sys.stdout, lineterminator="\n")
    if parser.parse_args().surface:
        return surface(writer)
    writer.writerow(
        (
            "level segments nearest_m order R_ohm X_ohm input_uW far_uW pct "
            "junction_uW source_minus_input_uW line_uW arms_uW sum_minus_far_uW"
        ).split()
    )
    for level in range(5):
        plan = Plan(refined(level))
        g = plan.geometry()
        abc = plan.solve(g)[-1]
        current = (abc[0] + abc[2])[plan.feeds[0]].item()
        z = 1 / current
        accepted = 0.5 * current.real * 1e6
        far = far_power(plan, g, abc, 24) * 1e6
        for order in (8, 16):
            upper, source, line, arms = fluxes(plan, g, abc, order)
            values = (
                z.real,
                z.imag,
                accepted,
                far,
                100 * far / accepted,
                upper,
                source - accepted,
                line,
                arms,
                upper + source + line + arms - far,
            )
            writer.writerow([level, plan.n, 2.0 ** (-level), order, *(f"{x:.6f}" for x in values)])


if __name__ == "__main__":
    main()
