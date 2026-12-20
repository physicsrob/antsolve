"""Checks independent of the sector projection, series expansions and radial scaling."""

from dataclasses import replace
from math import factorial, pi

import numpy as np
import torch

from ...bends import fields, rwg
from ...bends.test_rwg import K, _gauss, _joined, _self, _separated
from .efie import DEGREE, ETA, System, block
from .mesh import disk


def _vertex(p, q, n):
    """Direct Duffy product for two triangles meeting only at p[0] = q[0]."""
    nodes, weights = _gauss(n)
    idx = np.indices((n,) * 4).reshape(4, -1)
    rho, scale, t, s = nodes[idx]
    weight = weights[idx].prod(axis=0)
    a = (1 - t[:, None]) * p[1] + t[:, None] * p[2] - p[0]
    b = (1 - s[:, None]) * q[1] + s[:, None] * q[2] - q[0]
    result = np.zeros((3, 3), complex)
    # Split according to the larger of the two distances in barycentric coordinates.
    for u, v in ((rho, rho * scale), (rho * scale, rho)):
        x = p[0] + u[:, None] * a
        y = q[0] + v[:, None] * b
        r = np.linalg.norm(x - y, axis=-1)
        g = 4 * rho**3 * scale * weight * np.exp(-1j * K * r) / r
        result += (
            K**2 / 4 * np.einsum("n,nic,njc->ij", g, x[:, None] - p, y[:, None] - q, optimize=True)
            - g.sum()
        )
    return result


def pairs():
    """Check complete unsigned 3×3 local blocks including cancellation of scalar terms."""
    p = np.array([[0.0, 0, 0], [0.04, 0, 0], [0.008, 0.033, 0]])
    edge = p.copy()
    edge[2] = (0.013, -0.034, 0)
    cases = [
        ("self", p, _self(p, 24)),
        ("edge", edge, _joined(p, edge, 12)),
        ("vertex", -p, _vertex(p, -p, 12)),
        ("close", p + [0, 0.045, 0], _separated(p, p + [0, 0.045, 0])),
    ]
    coeff = np.array([(-1j * K) ** n / factorial(n) for n in range(DEGREE + 3)])

    def local(a, b, order):
        m = block(
            np.ascontiguousarray(a[None, :, :2]),
            np.ascontiguousarray(b[None, :, :2]),
            rwg._rule(order),
            rwg._smooth(6),
            2.0,
        )
        return np.einsum("p,pij->ij", coeff, m)

    def relative(x, y):
        return float(abs(x - y).max() / abs(y).max())

    for kind, q, expected in cases:
        for order in (12, 24):
            actual = local(p, q, order)
            yield dict(
                pair=kind,
                order=order,
                block_rel=relative(actual, expected),
                difference_rel=relative(actual[1:] - actual[:1], expected[1:] - expected[:1]),
                reverse_rel=relative(actual, local(q, p, order).T),
            )


def unrestricted(x, mesh):
    """Actual radius changed at k=1. Use the unscaled general triangular code."""
    physical = replace(mesh, points=mesh.points * x, hz=299.8e6 / 6.283185308)
    solved = rwg.solve(physical, order=24, degree=6, cutoff=2)
    pos, j = rwg.elements(physical, solved.outgoing)
    theta, phi, w = fields.sphere(10)
    far = fields.field(solved.k, (pos, j), theta, phi)
    q = fields.norm2(far, w) / (pi * x**2)
    return q, solved.outgoing / x, far / x


def controls(x=0.6):
    sides, rings, order = 12, 3, 20
    mesh = disk(sides, rings)
    system = System.build(mesh, sides, order=order, cutoff=2)
    q, slope, extinction = system.evaluate(x)
    current = system.current(x)
    outgoing = system.outgoing(current).numpy()
    full, far = system.full_sphere(x, current)
    flipped = System.build(disk(sides, rings, flip=True), sides, order=order, cutoff=2)
    _, other = flipped.full_sphere(x, flipped.current(x))
    independent, flux, direct = unrestricted(x, mesh)
    step = 1e-4 * x
    derivative = (unrestricted(x + step, mesh)[0] - unrestricted(x - step, mesh)[0]) / (2 * step)
    rng = np.random.default_rng(1982)
    v = rng.normal(size=len(current)) + 1j * rng.normal(size=len(current))
    random = torch.from_numpy(v)
    qrandom, _ = system.full_sphere(x, random)
    z = system.matrix(x)
    work = ETA * torch.vdot(random, z @ random).real.item() / pi
    averaged = ETA * torch.vdot(random, ((z + z.T) / 2) @ random).real.item() / pi
    return dict(
        integral_rel=full / q - 1,
        extinction_rel=extinction / q - 1,
        reverse_normals_rel=abs(far - other).max() / abs(far).max(),
        full_edge_rel=abs(outgoing - flux).max() / abs(flux).max(),
        full_field_rel=abs(far - direct).max() / abs(direct).max(),
        full_scattering_rel=q / independent - 1,
        full_derivative_rel=slope / derivative - 1,
        random_work_rel=work / qrandom - 1,
        averaged_work_rel=averaged / qrandom - 1,
    )
