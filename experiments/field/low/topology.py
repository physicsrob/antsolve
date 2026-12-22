"""A handled surface with two noncontractible, divergence-free currents."""

import json
from pathlib import Path

import numpy as np
from numpy.linalg import norm

from antsolve.solvers.joint import mesh
from antsolve.solvers.joint.integrals import self_matrix
from ..wall import control
from .projection import correction


def torus(around=8, cross=5):
    # An outward oriented swept circle. Angles measured in turns.
    psi = np.indices((around, cross)).reshape(2, -1).T / [around, cross]
    u, v = psi.T * (2 * np.pi)
    rho = 1 + 0.35 * np.cos(v)
    points = np.column_stack([rho * np.cos(u), rho * np.sin(u), 0.35 * np.sin(v)])
    a = np.arange(len(psi)).reshape(around, cross)
    b = np.roll(a, -1, axis=0)
    c, d = np.roll(b, -1, axis=1), np.roll(a, -1, axis=1)
    triangles = np.stack([a, b, c, a, c, d], axis=-1).reshape(-1, 3)
    return mesh.surface(points, triangles, closed=True), psi


def period_currents(body, psi, v):
    # Wrapped differences are locally exact with nonzero global periods.
    # Subtract the vertex-curl part without changing either period.
    flux = v @ psi
    flux -= np.round(flux)
    q, _ = np.linalg.qr(v[:, 1:])
    h = flux - q @ (q.T @ flux)
    local = np.sign(body.mapping)[:, :, None] * h[abs(body.mapping) - 1]
    assert norm(local.sum(axis=1)) < 1e-12
    assert norm(v.T @ h) < 1e-12
    assert np.linalg.matrix_rank(h) == 2
    return h


def evaluate(body, psi, order):
    # Use the unmodified tiny-k magnetic block as the static reference.
    k = control.K_PER_HZ * control.FREQ * 1e-6
    n = body.n
    v, delta, _ = correction(body, [(k, 1)], order)
    h = period_currents(body, psi, v)
    raw = self_matrix(body, k, dielectric=True, order=order)[:n, n:].real
    fixed = raw - delta
    return dict(
        order=order,
        vertices=len(psi),
        edges=n,
        divergence_free_dimensions=n - len(body.triangles) + 1,
        vertex_dimensions=np.linalg.matrix_rank(v).item(),
        vertex_raw=norm(v.T @ raw @ v),
        vertex_corrected=norm(v.T @ fixed @ v),
        mixed=norm(v.T @ fixed @ h),
        periods=(h.T @ raw @ h).tolist(),
        changed_periods=norm(h.T @ delta @ h),
    )


if __name__ == "__main__":
    body, psi = torus()
    data = [evaluate(body, psi, order) for order in (8, 16)]
    record = json.dumps(data, indent=2, allow_nan=False)
    print(record)
    Path(__file__).with_name("topology.json").write_text(record + "\n")
