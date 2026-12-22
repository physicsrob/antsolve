"""Probe the production angular quadrature without solving any antenna."""

from argparse import ArgumentParser
import csv

import numpy as np

from examples.feeder_clearance import doublet, support
from antsolve.solvers.joint import _spectrum as spectrum, metal

from ...physics.earth import kernel, reference
from . import replay


def _cases():
    def medium(mhz, sea=False):
        er, sigma = (81, 5) if sea else (13, 0.005)
        return er - 1j * 59.96 * (299.8 / mhz) * sigma

    bodies = (doublet().surface, support(0.05))
    k = 6.283185308 * 7.1 / 299.8
    soil = medium(7.1)
    feed, mast = [0, 0, 1], [0, 0.086, 2]
    yield "tips", soil, bodies, k, [-10, -0.025, 15], [10, 0.025, 15], None
    yield "mast", soil, bodies, k, feed, mast, None
    yield "mast_sea", medium(7.1, True), bodies, k, feed, mast, None
    probe = [30, 0, 3]
    yield "probe", soil, bodies, k, feed, probe, [probe]

    for name, eps, a, b in (
        ("air", 1, 0.3, 1),
        ("image", None, 0.3, 3),
        ("elevated", None, 20, 3),
        ("low", medium(300), 0.04, 0.13),
        ("vertical", medium(300, True), 0.04, 0),
        ("grazing", medium(300), 0.3, 3),
        ("lossless4", 4, 0.5, 1.25),
        ("lossless13", 13, 0.04, 0.13),
        ("lossless81", 81, 0.1, 0.3),
        ("small_loss", 13 - 1e-9j, 0.5, 1.25),
        ("near_air", 1 + 1e-6 - 1e-6j, 1, 1),
        ("near_real", 1 + 1e-6, 1, 1),
    ):
        source = [0, 0, a / 2]
        target = [0.6 * b, 0.8 * b, a / 2]
        patch = metal.sheet(source, 0.001 * min(a, 1), 1)
        yield name, eps, (patch,), 1, source, target, [target]


def _angular(eps, bodies, k, a, b, direction, points, order):
    result = np.zeros((3, 4), complex)
    shifts = np.zeros((len(bodies), 3))
    counts = [0, 0]
    for batch in spectrum.batches(bodies, k, eps, shifts, order, points=points):
        counts[int(batch.evanescent)] += len(batch.mu)
        mu, u = batch.mu, batch.u
        c = batch.d @ direction
        s = batch.d @ [-direction[1], direction[0]]
        rs, rp = spectrum.fresnel(eps, mu)[0].T
        terms = np.column_stack(
            [
                rs * s**2 - rp * (mu * c) ** 2,
                rs * c**2 - rp * (mu * s) ** 2,
                rp * u**2,
                -mu * u * c * rp,
            ]
        )
        weights = batch.weights * np.exp(-1j * (a * mu + b * u * c))
        if batch.evanescent:
            weights *= 1j
        result += np.stack([weights, -1j * mu * weights, -1j * u * c * weights]) @ terms
    return counts, result


def rows():
    for name, eps, bodies, k, source, target, points in _cases():
        a = k * (source[2] + target[2])
        delta = k * (np.array(target[:2]) - source[:2])
        b = np.linalg.norm(delta)
        direction = delta / b if b else np.array([1.0, 0.0])
        for n in (112, 160) if name.startswith("near_") else (28, 36):
            if eps is None:
                ref = kernel.image(a, b)
            else:
                ref = reference.contour(a, b, eps, order=n, image_removed=False)
            yield name, f"ref{n}", 0, 0, *ref.ravel()
        for order in (6, 10, 16):
            counts, value = _angular(eps, bodies, k, a, b, direction, points, order)
            yield name, f"order{order}", *counts, *value.ravel()


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="save raw observations")
    args = parser.parse_args()
    observations = list(rows())
    if args.write:
        with replay.DATA.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(replay.HEADER)
            writer.writerows(observations)
    replay.check(observations)
