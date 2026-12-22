"""Isolate cancellation in the magnetic block of an air-filled wall."""

from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np

from antsolve.solvers.joint import solid
from . import control as c
from .study import incident

SAVED = Path(__file__).with_name("loops.json")


def loops(body):
    """Curl of a continuous piecewise affine scalar, in signed edge amperes."""
    tri, local = np.nonzero(body.mapping > 0)
    edge = body.mapping[tri, local] - 1
    # Each column is one vertex hat. Its flux across a directed edge
    # is the difference of the hat values at that edge's endpoints.
    matrix = np.zeros((body.n, len(body.points)))
    matrix[edge, body.triangles[tri, (local + 1) % 3]] = 1
    matrix[edge, body.triangles[tri, (local + 2) % 3]] = -1
    assert (abs(matrix).sum(axis=1) == 2).all()
    flux = np.sign(body.mapping)[:, :, None] * matrix[abs(body.mapping) - 1]
    assert (flux.sum(axis=1) == 0).all()
    return matrix


def diagnostics(order):
    counts = (4, 1, 8)
    body = solid.box(c.CENTER, c.SIZE, counts)
    v = loops(body)
    n = body.n
    for ratio in (1.0, 0.1, 0.01):
        hz = c.FREQ * ratio
        k = hz * c.K_PER_HZ
        b = incident(body, k, 14)[:, 0]
        a = solid.matrix(body, k, 1, order=order)
        u = np.linalg.solve(a, b)
        air = -b[:n] @ u[:n] + b[n:] @ u[n:]
        ll = v.T @ a[:n, :n] @ v
        lk = v.T @ a[:n, n:] @ v
        yield dict(
            order=order,
            hz=hz,
            counts=counts,
            air=[air.real, air.imag],
            electric=np.linalg.norm(ll),
            magnetic=np.linalg.norm(lk),
            magnetic_unprojected=np.linalg.norm(a[:n, n:]),
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--orders", type=int, nargs="+", default=[8, 16])
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = json.loads(SAVED.read_text()) if args.write and SAVED.exists() else []
    for order in args.orders:
        if sum(row["order"] == order for row in data) == 3:
            continue
        rows = list(diagnostics(order))
        print(json.dumps(rows, allow_nan=False), flush=True)
        data.extend(rows)
        if args.write:
            SAVED.write_text(json.dumps(data, allow_nan=False, indent=2) + "\n")
