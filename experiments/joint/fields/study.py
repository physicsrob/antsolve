"""Compare the radiation and reception kernels to the outgoing exterior fields."""

import csv
from math import pi
import sys

import numpy as np
import torch

from antsolve.solvers.joint import fields, mesh
from antsolve.solvers.joint.types import Currents, ETA


def sources():
    # Off-center, with all six signed edges active on a tetrahedron.
    sheet = mesh.surface(
        [[0, 0, 0], [0.12, 0, 0], [0.12, 0.12, 0], [0, 0.12, 0]], [[0, 1, 2], [0, 2, 3]]
    )
    solid = mesh.surface(
        [[0, 0, 0], [0.09, 0, 0], [0, 0.08, 0], [0, 0, 0.07]],
        [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]],
        closed=True,
    )
    a = torch.tensor([-0.11, -0.08, -0.12], dtype=torch.float64)
    b = torch.tensor([0.015, 0.012, 0.035], dtype=torch.float64)
    j = torch.arange(1, 7, dtype=torch.float64) * (0.2 - 0.1j)
    m = torch.roll(j, 2) * (0.3 + 0.8j)
    return Currents(sheet, a, j[2:3]), Currents(solid, b, j, m)


def reception(bodies, k, n, p):
    """Use the reciprocal test and deliberately reverse its magnetic sign."""
    electric, magnetic = 0, 0
    for c in bodies:
        load = fields.incident(c.surface, k, c.shift, n, p, dielectric=c.m is not None)
        electric += load[: len(c.j)] @ c.j
        if c.m is not None:
            magnetic += load[len(c.j) :] @ c.m
    factor = -1j * k * ETA / (4 * pi)
    return (factor * (electric - magnetic)).item(), (factor * (electric + magnetic)).item()


def rows():
    bodies = sources()
    k = 2 * pi
    n = np.array([2.0, -1.0, 2.0]) / 3
    axes = np.array([[-4, 2, 5], [1, 2, 0]], dtype=float)
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    f = fields.far(bodies, k, n[None])[0].numpy()
    h = np.cross(n, f)
    r = np.array([10.0 * 2**i for i in range(8)])
    e_out, h_out = fields.near(bodies, k, r[:, None] * n)
    scale = r[:, None] * np.exp(1j * k * r[:, None])
    e_limits = scale * e_out.numpy()
    h_limits = scale * ETA * h_out.numpy()
    norm = np.linalg.norm

    for i, d in enumerate(r):
        yield dict(check="electric", radius_m=d, rel_error=norm(e_limits[i] - f) / norm(f))
        yield dict(check="magnetic", radius_m=d, rel_error=norm(h_limits[i] - h) / norm(h))

    for kind, limits, ref in (("electric", e_limits, f), ("magnetic", h_limits, h)):
        estimate = (limits[-3] - 6 * limits[-2] + 8 * limits[-1]) / 3
        error = norm(estimate - ref) / norm(ref)
        if not error < 1e-8:
            raise ArithmeticError(f"{kind} asymptotic residual {error}")
        yield dict(check=kind + "_extrapolated", radius_m="", rel_error=error)

    true, wrong = np.array([reception(bodies, k, n, p) for p in axes]).T
    for name, test in (("receive", true), ("wrong_sign", wrong)):
        error = norm(test - axes @ f) / norm(f)
        if not (error < 1e-12 if name == "receive" else error > 0.01):
            raise ArithmeticError(f"{name} discrepancy {error}")
        yield dict(check=name, radius_m="", rel_error=error)


if __name__ == "__main__":
    writer = csv.DictWriter(sys.stdout, ["check", "radius_m", "rel_error"], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows())
