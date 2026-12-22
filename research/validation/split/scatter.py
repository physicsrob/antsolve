"""Independent currents on a volume grid and the interfaces of one split cube."""

import argparse
import csv
from itertools import product
import sys

import numpy as np

from experiments.physics.volume import wave

K = 6.283185308 * 1e9 / 299.8e6
ETA = 376.73
SIDE = 0.060
MATERIALS = (2.1 - 0.02j, 10 - 0.2j)
X, Y, Z = np.eye(3)
VIEWS = np.vstack((np.eye(3), -np.eye(3), np.array(list(product((-1, 1), repeat=3))) / np.sqrt(3)))


def volume(n):
    from experiments.physics.volume.vie import Cube

    cube = Cube(n, SIDE, K, eta=ETA)
    chi = np.where(cube.points[:, 0] < 0, *MATERIALS) - 1
    for pol in (X, Y):
        source = wave.plane(cube, Z, pol)
        moment, e = cube.solve(source, chi, method="fft")
        extinction = 0.5 * np.vdot(source, moment).real
        loss = -K * cube.dv / (2 * ETA) * np.sum(chi.imag * (abs(e) ** 2).sum(axis=1))
        err = e - source - cube.apply(chi[:, None] * e)

        def radiation(directions):
            return wave.far(cube, moment, directions)

        yield pol, extinction, loss, np.linalg.norm(err) / np.linalg.norm(source), radiation


def surface(n):
    import torch
    from antsolve.solvers.joint import composite, fields
    from antsolve.solvers.joint.types import Currents

    obj = composite.LayeredBox((0, 0, 0), (SIDE,) * 3, (n,) * 3, axis=0, interfaces=(0,))
    body = composite.snapshot(obj)
    a = composite.matrix(body, K, MATERIALS, order=10)
    zero = torch.zeros(3, dtype=torch.float64)
    # fields.incident takes the direction *to the source*. wave.plane
    # takes the direction of propagation. Both use e^(+j omega t).
    rhs = np.stack(
        [fields.incident(body, K, zero, -Z, pol, dielectric=True).numpy() for pol in (X, Y)], axis=1
    )
    solved = np.linalg.solve(a, rhs)
    for pol, source, u in zip((X, Y), rhs.T, solved.T, strict=True):
        extinction = 0.5 * np.vdot(source, u).real
        currents = Currents(
            body, zero, torch.from_numpy(u[: body.n]), torch.from_numpy(u[body.n :])
        )

        def radiation(directions):
            return fields.far((currents,), K, directions).numpy()

        yield (
            pol,
            extinction,
            None,
            np.linalg.norm(a @ u - source) / np.linalg.norm(source),
            radiation,
        )


def record(method, n, pol, extinction, loss, residual, radiation):
    sample = radiation(VIEWS)
    optical = -2 * np.pi * (sample[2] @ pol).imag / (K * ETA)

    def sphere(order):
        directions, weights = wave.sphere_rule(order)
        return weights @ (abs(radiation(directions)) ** 2).sum(-1) / (2 * ETA)

    scattered = sphere(12)
    row = dict(
        method=method,
        side_cells=n,
        polarization="x" if pol is X else "y",
        residual=residual,
        extinction_W=extinction,
        optical_W=optical,
        scattered8_W=sphere(8),
        scattered_W=scattered,
        heat_W=extinction - scattered if loss is None else loss,
    )
    for i, vector in enumerate(sample):
        for label, value in zip("xyz", vector, strict=True):
            row[f"f{i}_{label}_re"] = value.real
            row[f"f{i}_{label}_im"] = value.imag
    return row


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("method", choices=("surface", "volume"))
    cli.add_argument("levels", nargs="+", type=int)
    args = cli.parse_args()
    method = surface if args.method == "surface" else volume
    stream = None
    for n in args.levels:
        if not 2 <= n or n % 2 or n > (12 if args.method == "surface" else 48):
            cli.error("use even levels from 2 to 12 (surface) or 48 (volume)")
        for values in method(n):
            row = record(args.method, n, *values)
            if stream is None:
                stream = csv.DictWriter(sys.stdout, list(row), lineterminator="\n")
                stream.writeheader()
            stream.writerow(row)
            sys.stdout.flush()


if __name__ == "__main__":
    main()
