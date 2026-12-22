"""A second interior loss rule, aligned with the two broad-face triangulations."""

from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
from scipy import linalg

from antsolve.solvers.joint.integrals import self_matrix, smooth_rule
from ...physics.boundary.body import Body
from . import control as c
from .study import incident, wall


def integrate(field, q, degree, depth):
    """Extrude each front triangle to its match on the back face."""
    xyz = field.xyz
    face = xyz[(xyz[:, :, 1] == xyz[:, :, 1].min()).all(axis=1)]
    a, b, d = face.transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(b - a, d - a), axis=1) / 2
    rule = smooth_rule(degree)
    point = rule[:, :3] @ face
    y, w = np.polynomial.legendre.leggauss(depth)
    x = np.repeat(point.reshape(-1, 3), depth, axis=0)
    x[:, 1] = c.CENTER[1] + c.THICKNESS / 2 * np.tile(y, len(point) * len(rule))
    weights = (area[:, None, None] * rule[None, :, 3, None] * (c.THICKNESS / 2 * w)).ravel()
    np.testing.assert_allclose(weights.sum(), np.prod(c.SIZE), rtol=2e-14)
    e, _ = field.potentials(q, x, interior=c.EPS)
    return -c.EPS.imag * field.k / (2 * c.ETA) * (weights @ np.sum(abs(e) ** 2, axis=1))


def study(rules=((5, 4), (6, 8), (5, 8), (6, 4))):
    body = wall((8, 1, 8), "center")
    k = c.K_PER_HZ * c.FREQ
    air, medium = [self_matrix(body, k, epsilon=eps, dielectric=True) for eps in (1, c.EPS)]
    q = linalg.solve(air + medium, incident(body, k, 14)[:, 0])
    work = np.vdot(q, medium @ q).real / 2
    field = Body(body.points, body.triangles, k)
    np.testing.assert_array_equal(field.mapping, body.mapping)
    print("Interior boundary work", work, flush=True)
    yield {"case": "center8", "work_W": work}
    for degree, depth in rules:
        heat = integrate(field, q, degree, depth)
        print(degree, depth, heat, flush=True)
        yield {"degree": degree, "depth": depth, "heat_W": heat}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    rows = []
    save = parser.parse_args().write
    for row in study():
        rows.append(row)
        if save:
            Path(__file__).with_name("prisms.json").write_text(
                json.dumps(rows, indent=2, allow_nan=False) + "\n"
            )
