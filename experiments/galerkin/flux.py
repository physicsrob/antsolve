"""Exterior energy flux at both ends of the explicit doublet feeder."""

import argparse
from itertools import product
from math import pi
import sys

import numpy as np
import torch

from compatibility.validation.mesh.regions import JUNCTION, SOURCE, _face
from compatibility.validation.mesh.thin_wire import nodes
from antsolve.kernels import NEC2, Plan

from . import observe, run
from .meshes import feeder

METHODS = ("legacy", "center", "galerkin")
HALVES = (0.30, 0.50, 0.70)
ORDERS = ((16, 12), (16, 18), (24, 18))
CASES = ((1, 0.05), (2, 0.05), (2, 0.1), (4, 0.1))
K = NEC2.two_pi
ETA = NEC2.eta


def box(model, upper, half, order):
    """Cube or box with three half-lengths in metres, pierced on the wire axes."""
    center, _ = JUNCTION if upper else SOURCE["doublet"]
    widths = np.broadcast_to(half, (3,))
    edges = tuple((v - h, v + h) for v, h in zip(center, widths, strict=True))
    locations, areas = [], []
    for axis, sign in product(range(3), (-1, 1)):
        value = center[axis] + sign * widths[axis]
        bounds = edges[:axis] + edges[axis + 1 :]
        cuts = []
        for wire in model.wires:
            a, b = sorted((wire.a[axis], wire.b[axis]))
            if a < value < b:
                point = wire.a[:axis] + wire.a[axis + 1 :]
                if point != wire.b[:axis] + wire.b[axis + 1 :]:
                    raise ValueError("the cuts must be normal to the wires")
                if all(lo < x < hi for x, (lo, hi) in zip(point, bounds)):
                    cuts.append((point, wire.radius))
        for points, weights in _face(bounds, cuts, order):
            locations.append(np.insert(points, axis, value, axis=1))
            areas.append((sign * np.eye(3)[axis]) * weights[:, None])
    return np.vstack(locations), np.vstack(areas)


def project(g, currents, points, order):
    """Independent dyadic E and curl H integrals for multiple sets of the same basis."""
    center, direction, length = g.center.numpy(), g.direction.numpy(), g.length.numpy()
    wavelength = g.wavelength.item()
    abc = np.stack([np.stack([v.numpy() for v in seq], axis=1) for seq in currents], axis=-1)
    # Use (1, sin(ks), cos(ks) - 1) to avoid subtracting large amplitudes per node.
    abc[:, 0] += abc[:, 2]
    nodes_x, w = nodes(order)
    e = np.empty((len(points), len(currents), 3), dtype=complex)
    h = np.empty_like(e)
    batch = max(1, 8192 // len(length))
    for start in range(0, len(points), batch):
        sl = slice(start, start + batch)
        delta = points[sl, None, :] / wavelength - center
        z = np.einsum("ijk,jk->ij", delta, direction)
        perp = delta - z[..., None] * direction
        rho = np.linalg.norm(perp, axis=-1)
        if (rho == 0).any():
            raise ValueError("each sample needs an off-axis radial direction")
        radial = perp / rho[..., None]
        phi = np.cross(direction, radial)
        # s = z + rho sinh(u) resolves the steep filament field, ds = R du.
        lo = np.arcsinh((-length / 2 - z) / rho)
        hi = np.arcsinh((length / 2 - z) / rho)
        panels = np.ceil((hi - lo) / 1.5).astype(int)
        half_step = (hi - lo) / (2 * panels)
        total = np.zeros((*z.shape, 3, len(currents)), dtype=complex)
        for panel in range(panels.max()):
            i, j = np.nonzero(panels > panel)
            du = half_step[i, j, None]
            u = lo[i, j, None] + du * (2 * panel + 1 + nodes_x)
            r = rho[i, j, None] * np.cosh(u)
            ks = K * (z[i, j, None] + rho[i, j, None] * np.sinh(u))
            q = K * r
            weight = du * w * np.exp(-1j * q) / r**2
            alpha = q**2 - 1 - 1j * q
            beta = 3 + 3j * q - q**2
            t = np.tanh(u)
            # Axial and radial components of the E dyadic and the azimuthal
            # component of curl G for H. Apply the same operator to all currents.
            response = np.stack(
                (alpha + beta * t**2, -beta * t / np.cosh(u), (1 + 1j * q) * rho[i, j, None]),
                axis=1,
            )
            basis = np.stack((np.ones_like(ks), np.sin(ks), -2 * np.sin(ks / 2) ** 2), axis=2)
            total[i, j] += ((response * weight[:, None, :]) @ basis) @ abc[j]
        axial, transverse, azimuthal = np.moveaxis(total, 2, 0)
        e[sl] = np.einsum("ijm,jk->imk", axial, direction) + np.einsum(
            "ijm,ijk->imk", transverse, radial
        )
        h[sl] = np.einsum("ijm,ijk->imk", azimuthal, phi)
    return (-1j * ETA / (4 * pi * K * wavelength)) * e, h / (4 * pi * wavelength)


def outward(g, currents, grid, order):
    """Real outward power in microwatts for each set of peak phasors."""
    points, areas = grid
    e, h = project(g, currents, points, order)
    return 0.5e6 * np.einsum("ijk,ik->j", np.cross(e, h.conj()).real, areas)


def strips(model, region, inner, outer, order):
    """Outward from the nominal metal on the exposed strips between two cubes."""
    locations, areas = [], []
    n_angle = order // 2
    phi = np.arange(n_angle)[:, None] * (2 * pi / n_angle)
    t, w = nodes(order)
    tags = {"drive_line": (3, 4), "upper_line": (3, 4), "arms": (1, 2)}[region]
    for wire in model.wires:
        if wire.tag not in tags:
            continue
        a, b = np.asarray(wire.a), np.asarray(wire.b)
        if region == "upper_line":
            a, b = b, a
        length = np.linalg.norm(b - a)
        axis = (b - a) / length
        normal = np.cos(phi) * np.array([0, 1, 0]) + np.sin(phi) * np.cross(axis, [0, 1, 0])
        cuts = np.linspace(0, length, wire.n + 1)
        cuts = np.r_[inner, cuts[(inner < cuts) & (cuts < outer)], outer]
        for lo, hi in zip(cuts, cuts[1:]):
            # A change in current slope may lie exactly at a strip edge.
            # Resolve both ends on the scale of the physical radius.
            span = np.arcsinh((hi - lo) / (2 * wire.radius))
            n = int(np.ceil(span / 2))
            u = (2 * np.arange(n)[:, None] + 1 + t) * span / (2 * n)
            x = wire.radius * np.sinh(u).ravel()
            weight = (wire.radius * np.cosh(u) * w * span / (2 * n)).ravel()
            s = np.r_[lo + x, hi - x]
            da = np.tile(weight, 2) * wire.radius * (2 * pi / n_angle)
            centers = a + s[:, None] * axis
            locations.append((centers[:, None, :] + wire.radius * normal).reshape(-1, 3))
            areas.append((da[:, None, None] * normal).reshape(-1, 3))
    return np.vstack(locations), np.vstack(areas)


@torch.no_grad()
def measurements(factor, spacing):
    p = Plan(feeder(factor, spacing=spacing).model)
    g = p.geometry()
    currents = [run.solve(p, g, method).currents["abc"] for method in METHODS]
    metrics = [observe.metrics(p, g, abc=abc) for abc in currents]
    accepted = 1e6 * np.array([m["accepted_w"] for m in metrics])
    radiated = 1e6 * np.array([m["radiated_w"] for m in metrics])
    for surface, field in ORDERS:

        def flow(grid):
            return outward(g, currents, grid, field)

        previous = None
        for half in HALVES:
            source = flow(box(p.m, False, half, surface)) - accepted
            upper = flow(box(p.m, True, half, surface))
            values = dict(
                accepted_uW=accepted,
                radiated_uW=radiated,
                global_uW=radiated - accepted,
                drive_uW=source,
                upper_uW=upper,
                remainder_uW=radiated - accepted - source - upper,
            )
            # Shell closure checks the integrations independently of the
            # requirement of zero power through a perfect conductor.
            if previous is not None:
                low, src0, top0 = previous
                drive, top, arms = [
                    flow(strips(p.m, region, low, half, surface))
                    for region in ("drive_line", "upper_line", "arms")
                ]
                values.update(
                    drive_line_strip_uW=drive,
                    upper_line_strip_uW=top,
                    arm_strip_uW=arms,
                    drive_closure_uW=source - src0 - drive,
                    upper_closure_uW=upper - top0 - top - arms,
                )
            else:
                values.update(
                    dict.fromkeys(
                        (
                            "drive_line_strip_uW",
                            "upper_line_strip_uW",
                            "arm_strip_uW",
                            "drive_closure_uW",
                            "upper_closure_uW",
                        ),
                        None,
                    )
                )
            previous = (half, source, upper)
            if not all(v is None or np.isfinite(v).all() for v in values.values()):
                raise ArithmeticError((factor, spacing, surface, field, half))
            for i, method in enumerate(METHODS):
                yield dict(
                    spacing_m=spacing,
                    factor=factor,
                    segments=p.n,
                    method=method,
                    surface_order=surface,
                    field_order=field,
                    half_side_m=half,
                    **{k: float(v[i]) if v is not None else "" for k, v in values.items()},
                )
        print(
            f"spacing {spacing} m, factor {factor}, surface {surface}, field {field}",
            file=sys.stderr,
            flush=True,
        )


@torch.no_grad()
def moves():
    """Move passive cuts on the 25-segment feeder, leaving physical apertures fixed."""
    base = feeder(1, spacing=0.05).model
    methods = ("center", "galerkin")
    for move in ("uniform", "shack", "arms", "both"):
        plan = Plan(feeder(1, move, spacing=0.05).model)
        g = plan.geometry()
        currents = [run.solve(plan, g, method).currents["abc"] for method in methods]
        metrics = [observe.metrics(plan, g, abc=abc) for abc in currents]
        for surface, field in (ORDERS[0], ORDERS[-1]):
            for half in HALVES:
                upper = outward(g, currents, box(base, True, half, surface), field)
                for method, read, power in zip(methods, metrics, upper, strict=True):
                    yield dict(
                        move=move,
                        method=method,
                        segments=plan.n,
                        surface_order=surface,
                        field_order=field,
                        half_side_m=half,
                        r_ohm=read["r_ohm"],
                        x_ohm=read["x_ohm"],
                        accepted_uW=1e6 * read["accepted_w"],
                        upper_uW=float(power),
                    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--moves", action="store_true", help="Run the fixed-count upper-box check")
    torch.set_num_threads(1)
    run.write(
        moves()
        if parser.parse_args().moves
        else (row for case in CASES for row in measurements(*case))
    )
