"""An isolated wall illuminated by a prescribed, source-free two-wire TEM field."""

from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from scipy import linalg

from antsolve.solvers.joint import mesh, solid
from antsolve.solvers.joint.integrals import self_matrix
from antsolve.solvers.joint.types import ETA, K_PER_HZ
from ...physics.boundary.body import Body
from . import control as c

EPS = c.EPS
SAVED = Path(__file__).with_name("measurements.json")
# counts, x spacing, frequency factor, self quadrature, evaluate finite loss?
CASES = {
    "base": ((4, 1, 8), "uniform", 1.0, 12, True),
    "low": ((4, 1, 8), "uniform", 0.1, 12, False),
    "lower": ((4, 1, 8), "uniform", 0.01, 12, False),
    "x6": ((6, 1, 8), "uniform", 1.0, 12, False),
    "x8": ((8, 1, 8), "uniform", 1.0, 12, False),
    "mid": ((6, 1, 12), "uniform", 1.0, 12, True),
    "order": ((6, 1, 12), "uniform", 1.0, 16, True),
    "center": ((6, 1, 12), "center", 1.0, 12, True),
    "graded": ((6, 1, 12), "graded", 1.0, 12, True),
    "thickness": ((6, 2, 12), "uniform", 1.0, 12, True),
    "depth": ((6, 2, 12), "center", 1.0, 12, True),
    "center8": ((8, 1, 8), "center", 1.0, 12, True),
}


def wall(counts, spacing):
    body = solid.box(c.CENTER, c.SIZE, counts)
    if spacing == "uniform":
        return body
    # Redistribute the existing x cuts. Connectivity and every face stay fixed.
    points = body.points.copy()
    _, i = np.unique(points[:, 0], return_inverse=True)
    points[:, 0] = np.asarray(c.xcuts(counts[0], spacing))[i]
    if spacing == "graded":
        _, j = np.unique(points[:, 2], return_inverse=True)
        points[:, 2] = c.CENTER[2] + np.asarray(c.end_cuts(c.HEIGHT, counts[2], EPS))[j]
    return mesh.surface(points, body.triangles, closed=True)


def incident(body, k, order):
    """Test [E, ηH] and its y derivative. The z origin is the wall midplane."""
    node, w = np.polynomial.legendre.leggauss(order)
    u, v = np.meshgrid((1 + node) / 2, (1 + node) / 2, indexing="ij")
    bary = np.stack((1 - u, u * (1 - v), u * v), axis=-1).reshape(-1, 3)
    weight = (np.outer(w, w) * u / 4).ravel()
    points = bary @ body.xyz
    x, y, z = points.transpose(2, 0, 1)
    phase = c.SCALE * np.exp(-1j * k * (z - c.CENTER[2]))

    def source(d):
        r2 = x * x + d * d
        return np.array([x / r2, d / r2, -2 * x * d / r2**2, (x * x - d * d) / r2**2])

    ex, ey, dx, dy = phase * (source(y - c.A) - source(y + c.A))
    xy = points[:, :, None, :2] - body.xyz[:, None, :, :2]

    def test(x, y):
        local = np.einsum("fqci,fqi,q->fc", xy, np.stack((x, y), axis=-1), weight)
        out = np.zeros(body.n, complex)
        np.add.at(out, abs(body.mapping) - 1, np.sign(body.mapping) * local)
        return out

    return np.stack(
        (np.r_[test(ex, ey), test(-ey, ex)], np.r_[test(dx, dy), test(-dy, dx)]), axis=1
    )


def volume_loss(body, k, current, order):
    """Reconstruct the interior field at an independent product Gauss rule."""
    field = Body(body.points, body.triangles, k)
    np.testing.assert_array_equal(field.mapping, body.mapping)
    nodes, weights = [], []
    for i, n in enumerate(order):
        q, w = np.polynomial.legendre.leggauss(n)
        if i == 0:
            # Integrate each half-width separately to resolve x=0.
            q = np.r_[q - 1, q + 1] / 2
            w = np.tile(w, 2) / 2
        nodes.append(c.CENTER[i] + c.SIZE[i] / 2 * q)
        weights.append(c.SIZE[i] / 2 * w)
    xyz = np.stack(np.meshgrid(*nodes, indexing="ij"), axis=-1).reshape(-1, 3)
    measure = np.prod(np.meshgrid(*weights, indexing="ij"), axis=0).ravel()
    e, _ = field.potentials(current, xyz, interior=EPS)
    return -EPS.imag * k / (2 * ETA) * (measure @ np.sum(abs(e) ** 2, axis=1))


def run(counts, spacing, ratio, order, material):
    """Use the installed operator, keeping the wall geometry and the drive separate."""
    assert c.ETA == ETA and c.K_PER_HZ == K_PER_HZ
    body = wall(counts, spacing)
    hz = c.FREQ * ratio
    k = hz * K_PER_HZ
    b = incident(body, k, 14)
    b0 = incident(body, k, 10)
    a = solid.matrix(body, k, 1, order=order)
    slope = solid.matrix(body, k, 1, order=order, derivative=True)
    lu, pivot = linalg.lu_factor(a)
    rcond, info = linalg.lapack.zgecon(lu, np.linalg.norm(a, 1))
    assert info == 0 and rcond > 0
    u = linalg.lu_solve((lu, pivot), b)
    q, qy = u.T
    rhs, by = b.T
    sign = np.repeat([1.0, -1.0], body.n)
    air = -rhs @ (sign * q)
    air_y = -2 * by @ (sign * q)
    rhs_slope = slope @ q
    material_slope = q @ (sign * rhs_slope)
    mixed_slope = 2 * qy @ (sign * rhs_slope)
    # Differentiate extinction minus exterior radiation at epsilon=1-i*tau.
    # The one-sided air operator is exactly A/2 at tau=0.
    dq = 1j * linalg.lu_solve((lu, pivot), rhs_slope)
    heat_slope = 0.5 * (np.vdot(dq, rhs) - np.vdot(dq, a @ q) / 2 - np.vdot(q, a @ dq) / 2).real
    out = dict(
        counts=counts,
        spacing=spacing,
        hz=hz,
        order=order,
        unknowns=len(a),
        condition_1norm=1 / rcond,
        residual=np.linalg.norm(a @ u - b) / np.linalg.norm(b),
        excitation_change=np.linalg.norm(b - b0) / np.linalg.norm(b),
        heat_slope_W=heat_slope,
    )
    for key, z in (
        ("air", air),
        ("air_y", air_y),
        ("material", material_slope),
        ("mixed", mixed_slope),
    ):
        out[key] = [z.real, z.imag]
    if material:
        interior = self_matrix(body, k, epsilon=EPS, dielectric=True, order=order)
        q = linalg.solve(a / 2 + interior, rhs)
        out["heat_W"] = 0.5 * (np.vdot(q, rhs) - np.vdot(q, a @ q) / 2).real
        out["volume_coarse_W"] = volume_loss(body, k, q, (6, 5, 10))
        out["volume_W"] = volume_loss(body, k, q, (10, 8, 16))
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("cases", nargs="*", help="case names, default all")
    parser.add_argument("--write", action="store_true", help="append new cases to the saved record")
    args = parser.parse_args()
    rows = json.loads(SAVED.read_text()) if args.write and SAVED.exists() else {}
    for name in args.cases or CASES:
        if name not in CASES:
            parser.error(f"unknown case {name}")
        if name in rows:
            continue
        print(f"Running {name}", flush=True)
        rows[name] = run(*CASES[name])
        print(json.dumps(rows[name], allow_nan=False), flush=True)
        if args.write:
            SAVED.write_text(json.dumps(rows, allow_nan=False, indent=2) + "\n")
