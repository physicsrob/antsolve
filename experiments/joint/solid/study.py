"""Directly compare the installed two-sided matrix with analytical sphere reactions."""

from argparse import ArgumentParser
import csv
from pathlib import Path

import numpy as np

from antsolve.solvers.joint import solid
from antsolve.solvers.joint.types import ETA

from ...physics.boundary.reference import mie, plane, point_source, source_slope
from ...physics.mie import reaction, self_slopes
from .compare import SAVED, summarize


K, RADIUS, DISTANCE = 10.0, 0.1, 0.2


def incident(body):
    """Independent quadrature on a collapsed square. Also test the rotated dipoles."""
    u, w = np.polynomial.legendre.leggauss(6)
    u = (u + 1) / 2
    i, j = np.meshgrid(u, u, indexing="ij")
    rule = np.stack((i, (1 - i) * j, (1 - i) * (1 - j)), axis=-1).reshape(-1, 3)
    weights = ((1 - i) * np.outer(w, w) / 2).ravel()
    points = rule @ body.xyz
    moments = (points[:, :, None, :] - body.xyz[:, None, :, :]) * weights[None, :, None, None] / 2
    points = points.reshape(-1, 3)

    def test(e, h):
        fields = np.stack((e, ETA * h), axis=-1).reshape(len(body.xyz), len(rule), 3, 2)
        local = np.einsum("fqbi,fqic->fbc", moments, fields)
        q = np.zeros((body.n, 2), complex)
        np.add.at(q, np.abs(body.mapping) - 1, np.sign(body.mapping[:, :, None]) * local)
        return q.T.ravel()

    x, z = np.array([1, 2, 0]) / np.sqrt(5), np.array([2, -1, 2]) / 3
    tilted = np.stack((x, np.cross(z, x), z), axis=1)
    loc = np.array([0, 0, DISTANCE])
    rhs, slope, sources, axes = [], [], [], []
    for frame in (np.eye(3), tilted):
        for direction in np.eye(3)[[2, 0]]:
            sources.append(frame @ loc)
            axes.append(frame @ direction)
            for column, field in ((rhs, point_source), (slope, source_slope)):
                e, h = field(K, points @ frame, loc, direction)
                column.append(test(e @ frame.T, h @ frame.T))
    return np.stack(rhs, axis=1), np.stack(slope, axis=1), test(*plane(K, points)), sources, axes


def response(body, eps, drives):
    """Compute the field reaction and its distance and material derivatives."""
    b, db, wave, sources, axes = drives
    rhs = np.column_stack((b, wave))
    a = solid.matrix(body, K, eps)
    da = solid.matrix(body, K, eps, derivative=True)
    u = np.linalg.solve(a, rhs)
    du = np.linalg.solve(a, -(da @ u))
    s = np.repeat([-1, 1], body.n)
    q = u[:, :-1]
    z = (b.T * s) @ q
    de = (b.T * s) @ du[:, :-1]
    # Both the source and the receiver move. Apply reciprocity in the signed metric.
    dd = 2 * np.sum(db * s[:, None] * q, axis=0)
    z0 = reaction(K, RADIUS, np.array(sources), np.array(axes), eps, order=64)
    de0 = reaction(
        K, RADIUS, np.array(sources), np.array(axes), eps, order=64, material_derivative=True
    )
    _, dd0, _ = self_slopes(K, RADIUS, DISTANCE, eps)
    for j, which in enumerate(("radial", "tangent", "tilted_radial", "tilted_tangent")):
        yield which, z[j, j], z0[j, j], de[j, j], de0[j, j], dd[j], dd0[j % 2]
    for j in range(2):
        for i in range(2, 4):
            yield f"transfer_{j}_{i}", z[j, i], z0[j, i], de[j, i], de0[j, i], None, None

    analyzer = -1j * K * ETA / (4 * np.pi) * np.stack((wave.conj(), -s * wave))
    far, slope = analyzer @ u[:, -1], analyzer @ du[:, -1]

    def analytical(material):
        return np.array(mie(K * RADIUS, material)[2:]) * RADIUS

    def slope_at(h):
        return (analytical(eps + h) - analytical(eps - h)) / (2 * h)

    f0, s0 = analytical(eps), slope_at(1e-5)
    np.testing.assert_allclose(s0, slope_at(1e-4), rtol=0, atol=3e-11)
    for j, which in enumerate(("forward", "back")):
        yield which, far[j], f0[j], slope[j], s0[j], None, None


def rows():
    for level in (2, 3, 4):
        for matched in [True, False] if level == 4 else [True]:
            body = solid.sphere([0, 0, 0], RADIUS, level, match_volume=matched)
            drives = incident(body)
            for eps in (1, 2, 4 - 0.2j) if matched else (2,):
                print(f"level {level}, match volume {matched}, permittivity {eps}", flush=True)
                for name, *values in response(body, eps, drives):
                    row = dict(
                        level=level,
                        match=int(matched),
                        eps=eps.real,
                        loss=-eps.imag or 0,
                        case=name,
                    )
                    for key, value in zip(
                        ("value", "mie", "slope", "mie_slope", "distance", "mie_distance"),
                        values,
                        strict=True,
                    ):
                        for end, component in (("re", "real"), ("im", "imag")):
                            row[f"{key}_{end}"] = (
                                "" if value is None else f"{getattr(value, component):.12g}"
                            )
                    yield row


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", nargs="?", type=Path, const=SAVED, help="save the reactions")
    args = parser.parse_args()
    data = list(rows())
    summarize(data)
    if args.write:
        with args.write.open("w", newline="") as f:
            writer = csv.DictWriter(f, data[0], lineterminator="\n")
            writer.writeheader()
            writer.writerows(data)
