"""Fixed-basis checks of the round source against detached conductors and solids."""

import csv
from pathlib import Path
from time import process_time

import numpy as np

from experiments.assembly.solids.study import dyadic, samples
from antsolve.solvers.joint import round
from antsolve.solvers.joint.mixed import mutual
from antsolve.solvers.joint.solid import cube
from antsolve.solvers.joint.types import K_PER_HZ
from tests.joint.fixtures import tetrahedron
from tests.joint.test_mutual import bend, ring_samples


def basis(body, k):
    """Weight every physical vector basis by an independent area rule."""
    if isinstance(body, round.RoundTube):
        vectors = []
        for unit in np.eye(body.n):
            x, j = ring_samples(body, k, unit)
            vectors.append(j)
        return x, np.stack(vectors).transpose(2, 0, 1)
    return samples(body, 10)


def direct(target, source, k, delta, dielectric, h):
    x, y = basis(target, k), basis(source, k)
    n = 2 * target.n if dielectric else target.n

    def at(shift):
        return dyadic(x, y, k, shift)[:n, : source.n]

    slopes = [(at(delta + step) - at(delta - step)) / (2 * h) for step in h * np.eye(3)]
    return np.stack([at(delta), *slopes])


def block(target, source, k, delta, dielectric, order):
    def evaluate(derivative):
        start = process_time()
        a = mutual(
            target, source, k, delta, dielectric=dielectric, order=order, derivative=derivative
        )
        print(a.shape, order, f"{process_time() - start:.3f} CPU s", flush=True)
        return a

    return np.stack([evaluate(False), *evaluate(True)])


def checks():
    a = round.Path([0, 0, 0.125], [0, 0, -1]).line(0.125, 2).tube(0.01, m=1)
    b = round.Path([0, 0, 0], [0, 0, 1]).line(0.1, 2).tube(0.014, m=2)
    for name, args, h in [
        ("parallel", (a, b, 4.0, np.array([0.16, -0.09, 0.01]), False), 2.5e-6),
        ("bend", (tetrahedron(), bend(), 3.0, np.array([0.13, -0.21, 1.5]), True), 2.5e-5),
    ]:
        reference = direct(*args, h)
        yield name + "_direct", block(*args, 6), reference

    a = round.Path([0, 0, 0.04], [0, 0, -1]).line(0.04, 3).tube(0.001, m=7)
    b = round.Path([0, 0, 0], [0, 0, 1]).line(0.04, 3).tube(0.001, m=7)
    leg = round.Path([0, 0, 0], [0, 0, 1]).line(14.0, 5).tube(0.001, m=3)
    pole = round.Path([0, 0, 2], [0, 0, 1]).line(12.0, 4).tube(0.01, m=2)
    for name, target, source, hz, delta in [
        ("gap", a, b, 1.8e9, np.array([0.0022, 0.0, 0.0])),
        ("support", leg, pole, 7.1e6, np.array([0.0, 0.061, 0.0])),
    ]:
        k = hz * K_PER_HZ
        base = block(target, source, k, delta, False, 6)
        fine = block(target, source, k, delta, False, 10)
        reverse = block(source, target, k, -delta, False, 6)
        reverse[1:] *= -1
        yield name + "_refine", base, fine
        yield name + "_exchange", base, reverse.swapaxes(-2, -1)

    dipole = round.dipole([0, 0, -0.25], [0, 0, 0.25], 0.001, 0.004, arm=2, parts=3, m=2).surface
    args = (
        cube([0, 0, 0], 0.08, 1),
        dipole,
        300e6 * K_PER_HZ,
        np.array([-0.075, 0.025, 0.155]),
        True,
    )
    yield "cube_refine", block(*args, 6), block(*args, 9)


def main():
    rows = [["check", "quantity", "block", "reference_norm", "difference_norm"]]
    for label, actual, reference in checks():
        count = 2 if label.startswith(("bend", "cube")) else 1
        for component, x, y in zip(("matrix", "dx", "dy", "dz"), actual, reference, strict=True):
            for name, a, b in zip(("E", "H"), np.vsplit(x, count), np.vsplit(y, count)):
                rows.append([label, component, name, np.linalg.norm(b), np.linalg.norm(a - b)])
    with Path(__file__).with_name("checks.csv").open("w", newline="") as file:
        csv.writer(file, lineterminator="\n").writerows(rows)


if __name__ == "__main__":
    main()
