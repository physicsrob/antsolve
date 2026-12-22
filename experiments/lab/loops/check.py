"""Compare the two dielectric self reactions in a complete driven assembly."""

from argparse import ArgumentParser
from contextlib import contextmanager
import json
from math import pi
from pathlib import Path
from resource import RUSAGE_CHILDREN, RUSAGE_SELF, getrusage
from unittest.mock import patch

import numpy as np
import torch
from torch.autograd import forward_ad

from antsolve import DefaultSolver
from antsolve.design import Soil
from antsolve.solvers.joint import Port, box, solid, surface
from antsolve.solvers.joint.types import ETA
from ...field.low.topology import torus


CENTER = (0.105, 0.125, 0.25)
SIZE = (0.130, 0.064, 0.15)
SAVED = Path(__file__).with_name("systems.json")
EARTH = Soil(13, 0.005)


def cpu():
    stats = [getrusage(who) for who in (RUSAGE_SELF, RUSAGE_CHILDREN)]
    return sum(r.ru_utime + r.ru_stime for r in stats)


def pair(value):
    z = complex(value.item() if isinstance(value, torch.Tensor) else value)
    return [z.real, z.imag]


def strip():
    # Continuous horizontal metal, a unit voltage rise across the central band.
    x = np.array([-0.18, -0.12, -0.06, -0.015, 0.015, 0.06, 0.12, 0.18])
    points = np.array([[a, b, 0.25] for a in x for b in (-0.02, 0, 0.02)])
    a = np.array([3 * i + j for i in range(7) for j in range(2)])
    faces = np.stack([a, a + 3, a + 4, a, a + 4, a + 1], axis=-1).reshape(-1, 3)
    plate = surface(points, faces)
    field = np.zeros((len(faces), 3))
    field[12:16, 0] = 1 / 0.03
    return Port(plate, field)


def ring():
    body, _ = torus(6, 4)
    return surface(body.points * 0.035 + (-0.10, -0.128, 0.245), body.triangles, closed=True)


def prepare(hz, order, ground, second=False):
    bodies = [box(CENTER, SIZE, (2, 1, 2))]
    if second:
        bodies.append(ring())
    return DefaultSolver().prepare_surfaces(
        strip(),
        frequency_hz=hz,
        order=order,
        mutual_order=8,
        solids=tuple(bodies),
        ground=ground,
        ground_order=8,
    )


@contextmanager
def projection(system, enabled):
    # Both the cached value path and live AD ultimately call solid.matrix.
    # Keep metal and mutual blocks fixed. Never carry a dielectric block over.
    system._reactions.media.clear()
    original = solid.matrix
    calls = []

    def evaluate(*args, **options):
        calls.append(options.get("derivative", False))
        return original(*args, **(options | dict(loop_correction=enabled)))

    with patch.object(solid, "matrix", evaluate):
        yield
    assert False in calls


def volume(tx, order):
    # Evaluate the *bare* antenna E field inside the future solid.
    # For a fixed 1 V drive dY/deps = i k integral(E.E) / eta.
    points, weights = [], []
    nodes, rule = np.polynomial.legendre.leggauss(order)
    for center, length in zip(CENTER, SIZE, strict=True):
        points.append(center + length * nodes / 2)
        weights.append(length * rule / 2)
    xyz = np.stack(np.meshgrid(*points, indexing="ij"), axis=-1).reshape(-1, 3)
    w = np.prod(np.meshgrid(*weights, indexing="ij"), axis=0).ravel()
    e = tx.near_field(xyz)[0].numpy(force=True)
    dy = 1j * tx.k / ETA * (w @ (e * e).sum(1))
    dp = tx.k / (2 * ETA) * (w @ (abs(e) ** 2).sum(1))
    return dy, dp


def weak(hz, order, ground=None):
    system = prepare(hz, order, ground)
    bare = system.without_solid().solve()
    first = volume(bare, 4)
    dy, dp = volume(bare, 6)
    result = dict(
        hz=hz,
        order=order,
        earth=bool(ground),
        n=system.unknowns,
        bare=pair(bare.current),
        dY=pair(dy),
        dP=dp,
        quadrature=max(abs(first[0] / dy - 1), abs(first[1] / dp - 1)),
    )
    for label, use in (("raw", False), ("fixed", True)):
        with projection(system, use), forward_ad.dual_level():
            tau = forward_ad.make_dual(
                torch.zeros((), dtype=torch.float64), torch.ones((), dtype=torch.float64)
            )
            tx = system.solve(epsilon_r=1 - 1j * tau)
            current, tangent = forward_ad.unpack_dual(tx.current)
            heat, derivative = forward_ad.unpack_dual(tx.absorbed_power(order=8))
            result[label] = dict(
                Y=pair(current),
                dY=pair(1j * tangent),
                heat=heat.item(),
                dP=derivative.item(),
                residual=tx.relative_residual,
            )
    return result


def coupled(hz, order, eps, ground=None, grad=False):
    system = prepare(hz, order, ground, True)
    result = dict(
        hz=hz,
        order=order,
        earth=bool(ground),
        n=system.unknowns,
        materials=[pair(eps), pair(2.3 - 0.08j)],
    )

    def drive(x):
        dielectric = (eps + (1 - 0.04j) * x, 2.3 - 0.08j)
        shifts = ((0, 0, 0), (0, 0, 0), (0, 0.02 * x, 0.008 * x))
        return system.solve(epsilon_r=dielectric, shifts=shifts)

    for label, use in (("raw", False), ("fixed", True)):
        with projection(system, use):
            x = torch.zeros((), dtype=torch.float64, requires_grad=grad)
            tx = drive(x)
            heat = tx.absorbed_powers(order=8)
            row = dict(
                Y=pair(tx.current),
                Z=pair(tx.impedance),
                heat=heat.detach().tolist(),
                input=tx.accepted_power.item(),
                residual=tx.relative_residual,
            )
            if grad:
                row["slope"] = torch.autograd.grad(heat.sum(), x)[0].item()
                h = 0.001
                row["centered"] = (
                    (drive(h).absorbed_power(order=8) - drive(-h).absorbed_power(order=8)) / (2 * h)
                ).item()
            with torch.no_grad():
                power = tx.power_split(order=8)
                row.update(radiated=power.radiated.item(), earth=power.ground.item())
                direction = (0.0, 0.6, 0.8)
                far = tx.far_field([direction])[0, 0].item()
                rx = system.solve(
                    epsilon_r=(eps, 2.3 - 0.08j), voltage=0, incident=(direction, (1, 0, 0))
                )
                row["reciprocity"] = abs(-1j * tx.k * ETA * rx.current.item() / (4 * pi * far) - 1)
            result[label] = row
    return result


CASES = {
    "low8": (weak, 71_000, 8),
    "low12": (weak, 71_000, 12),
    "hf": (weak, 7.1e6, 12),
    "vhf": (weak, 325e6, 12),
    "soil": (weak, 325e6, 12, EARTH),
    "two8": (coupled, 71_000, 8, 4 - 0.2j),
    "two12": (coupled, 71_000, 12, 4 - 0.2j),
    "strong": (coupled, 325e6, 12, 25 - 1j),
    "earth": (coupled, 325e6, 12, 25 - 1j, EARTH, True),
}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*")
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--refresh", action="store_true")
    parser.add_argument("--cpu", type=float, default=82)
    args = parser.parse_args()
    write = args.write or args.refresh
    data = json.loads(SAVED.read_text()) if write and SAVED.exists() else {}
    for name in args.cases or CASES:
        if name not in CASES:
            parser.error(f"unknown case {name}")
        if name in data and not args.refresh:
            continue
        if cpu() > args.cpu:
            print("Stopped before", name, flush=True)
            break
        fn, *params = CASES[name]
        data[name] = fn(*params)
        print(name, round(cpu(), 2), json.dumps(data[name], allow_nan=False), flush=True)
        if write:
            SAVED.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
