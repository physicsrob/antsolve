"""Infer line parameters from two finite U shapes with a common launch."""

from argparse import ArgumentParser
import csv
from dataclasses import dataclass
from itertools import combinations
from math import pi
from pathlib import Path

import numpy as np
import torch

from antsolve import DefaultSolver
from antsolve.solvers.coated import RoundConductor
from antsolve.solvers.joint import TubePath, ring_current

from .check import FREQ, REFERENCE, check, record

CORE = 0.001
RADIUS = 0.0015
EPS = 2.3 - 0.01j
DISTANCE = 0.050
BEND = 0.005


def line(height, level=1, m=1):
    """Follow the conductor from one open rim through the launch to the other."""
    wire = TubePath((0, -DISTANCE / 2, height), (0, 0, -1), first=(0, 1, 0))
    wire.line(0.3, 5 * level, grading=3).line(0.7, 2 * level)
    wire.line(height - 2, (height - 2) * level)
    wire.line(0.7, 2 * level).line(0.3 - BEND, 5 * level, grading=-3)
    wire.arc(BEND, (0, 1, 0), 3 * level)
    wire.line(DISTANCE - 2 * BEND, 4 * level, drive=True)
    wire.arc(BEND, (0, 0, 1), 3 * level)
    wire.line(0.3 - BEND, 5 * level, grading=3).line(0.7, 2 * level)
    wire.line(height - 2, (height - 2) * level)
    wire.line(0.7, 2 * level).line(0.3, 5 * level, grading=-3)
    return wire.port(CORE, m=m)


@dataclass
class Samples:
    height: int
    feed: complex
    z: np.ndarray
    differential: np.ndarray
    common: np.ndarray
    weights: np.ndarray


def sample(solution, height):
    # Three-point Gauss rules integrate squared quadratic ring currents exactly.
    body = solution.currents[0]
    tube = body.surface
    x, w = np.polynomial.legendre.leggauss(3)
    u = (x + 1) / 2
    i = np.flatnonzero(tube.tangent[:, 2] == 1)[:, None]
    z = tube.origin[i, 2] + u * tube.length[i]
    right = ring_current(body, i, u).numpy()
    # The left leg runs down in path order. Both readings use that path's sign.
    left = ring_current(body, tube.panels - 1 - i, 1 - u).numpy()
    return Samples(
        height,
        solution.current.item(),
        z,
        (right + left) / 2,
        (right - left) / 2,
        w * tube.length[i] / 2,
    )


def window(data, inset):
    keep = (inset < data.z) & (data.z < data.height - inset)
    weight = np.sqrt(data.weights[keep])
    signal = data.differential[keep] * weight
    norm = np.linalg.norm(signal)
    common = np.linalg.norm(data.common[keep] * weight) / norm
    return data.z[keep], signal / norm, weight / norm, common


def waves(gamma, z, signal, weight):
    """Fit both amplitudes, then project out their changes for the phase step."""
    signed_z = np.column_stack((-z, z))
    basis = np.exp(gamma * signed_z) * weight[:, None]
    q, r = np.linalg.qr(basis)
    amplitudes = np.linalg.solve(r, q.conj().T @ signal)
    residual = signal - basis @ amplitudes
    slope = (basis * signed_z) @ amplitudes
    slope -= q @ (q.conj().T @ slope)
    return amplitudes, residual, slope


def extract(first, second, inset=2):
    """Share only the propagation constant. Keep the reflection coefficients free."""
    data = [window(s, inset) for s in (first, second)]
    gamma = 2j * pi * FREQ / 3e8
    for _ in range(20):
        amplitudes, residual, slope = zip(*(waves(gamma, *d[:3]) for d in data), strict=True)
        jac = np.concatenate(slope)
        step = np.vdot(jac, np.concatenate(residual)) / np.vdot(jac, jac)
        if abs(step) < 1e-14:
            break
        gamma += step
    else:
        raise ArithmeticError("wave fit failed to converge")

    zc = (second.feed - first.feed) / (2 * np.linalg.det(amplitudes))
    return (
        gamma,
        zc,
        max(map(np.linalg.norm, residual)),
        max(d[-1] for d in data),
        np.linalg.cond(amplitudes),
    )


def reference(coated):
    if coated:
        wire = RoundConductor(CORE, outer_radius=RADIUS, epsilon_r=EPS)
    else:
        wire = RoundConductor(CORE)
    result = DefaultSolver().line_parameters(wire, wire, spacing=DISTANCE, frequency_hz=FREQ)
    return result.propagation_constant.item(), result.characteristic_impedance.item()


def run(bare_only, controls):
    settings = {"primary": (1, 1, 8)}
    if controls:
        settings.update(axial=(2, 1, 8), angular=(1, 2, 8), order=(1, 1, 10))
    materials = {"bare": None}
    if not bare_only:
        from antsolve.solvers.joint import Jacket

        materials["coated"] = Jacket(RADIUS, EPS)
    for name, (level, m, order) in settings.items():
        extended = controls and name == "primary"
        heights = (20, 26, 35) if extended else (20, 26)
        samples = {key: [] for key in materials}
        for height in heights:
            port = line(height, level, m)
            model = DefaultSolver().prepare_surfaces(port, frequency_hz=FREQ, order=order)
            for key, jacket in materials.items():
                result = model.solve(jacket=jacket) if jacket else model.solve()
                samples[key].append(sample(result, height))
        for key, group in samples.items():
            for a, b in combinations(group, 2):
                for inset in (2, 4) if extended else (2,):
                    case = name, a.height, b.height, inset
                    yield record(key, case, *extract(a, b, inset))
    for key in materials:
        yield record(key, REFERENCE, *reference(key == "coated"))


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--bare-only", action="store_true", help="run the uncoated control alone")
    cli.add_argument(
        "--controls", action="store_true", help="vary length, inset, mesh and integration"
    )
    cli.add_argument("--output", type=Path, help="save the comparisons as CSV")
    args = cli.parse_args()
    with torch.no_grad():
        rows = list(run(args.bare_only, args.controls))
    if args.output:
        with args.output.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    check(rows, bare_only=args.bare_only, controls=args.controls)
