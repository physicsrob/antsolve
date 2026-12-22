"""Change only the axial logarithmic drop and let the polarization readjust."""

import csv
from argparse import ArgumentParser
from math import pi
from pathlib import Path

import numpy as np
import torch
from scipy import sparse

from antsolve import DefaultSolver
from antsolve.solvers._conventions import ETA, K_PER_HZ
from antsolve.solvers.joint import Jacket, _jacket, _polarization

from ..axial.routed import CASES, EPS, MESHES, make_port
from ..endfaces.flux import _line


def effective(tube, outer, k):
    """Eliminate the interior auxiliary profiles with their axial magnetic forcing."""
    a, n = tube.a, tube.panels
    m, d, h = _line(tube.length / a)
    r, axial = (x.numpy() for x in _polarization._section(tube, outer, np.zeros(2), 10))
    # Quadratic coefficients alternate nodes and bubbles, including both rims.
    nodes = np.arange(2 * n + 1)
    metal = np.r_[nodes[2:-1:2], nodes[1:-1:2]]
    flux = 2 * n + np.arange(len(axial) * (2 * n + 1)).reshape(len(axial), -1)
    fixed = np.r_[0 : 2 * n, flux[0, metal], flux[:, 0], flux[:, -1]]
    hidden = flux[1:, 1:-1].ravel()
    link = sparse.kron(r[:1, 1:], h @ d)
    gram = (
        sparse.bmat(
            [
                [r[0, 0] * h, link],
                [link.T, sparse.kron(r[1:, 1:], d.T @ h @ d) + sparse.kron(axial, m)],
            ],
            format="csr",
        )
        * a
    )

    # For a wall-zero radial shape g, integrate g' log(x) by parts.
    # Its result is the same radial Gram entry as 1 times -g.
    ratio = outer.item() / a
    mean = (np.log(ratio) / (1 - ratio**-2) - 0.5) / (2 * pi)
    moment = np.r_[mean, r[0, 2:]]
    lift = sparse.kron(moment[None, :], m[metal]) * (k * a * a)
    lift = sparse.hstack((sparse.csr_matrix((tube.n, 2 * n)), lift), format="csr")
    free = lift[:, hidden]
    system = gram[hidden][:, hidden].tocsc()
    response = sparse.linalg.splu(system).solve(free.T.toarray())
    drop = lift[:, fixed].toarray() - response.T @ gram[hidden][:, fixed]
    # With continuous radial resolution and zero axial derivative cost,
    # the response reduces to the area-weighted variance of log(r/a).
    variance = 0.25 - (ratio * np.log(ratio) / (ratio**2 - 1)) ** 2
    area = outer.item() ** 2 - a**2
    uniform = variance * k**2 * area / (4 * pi) * a * m[metal][:, metal]
    return drop, free @ response, uniform


def measure(grid):
    length, span, hz, a, b = CASES["wide"]
    k = hz * K_PER_HZ
    eps, factor = EPS["lossy"], 1j * ETA * k
    chi = eps - 1
    count, parts, order = MESHES[grid]
    port = make_port(length, span, a, count, parts)
    problem = DefaultSolver().prepare_surfaces(port, frequency_hz=hz, order=order)
    (tube,) = problem._metal
    layers = _jacket.layers((tube,), k, Jacket(b, eps))
    bound, link, projection, (metric,) = _jacket._blocks(
        (tube,), k, layers, (), order, order, {}, ()
    )
    air = problem._reactions._metal(tube, None).numpy()
    w = projection.numpy().real
    outer = layers[0].outer_radius
    true_drop, update, uniform = effective(tube, outer, k)
    drop = true_drop - _jacket._inductance(tube, outer).numpy() @ w
    gain = chi * update
    rhs = problem._drives[0].numpy().ravel()
    load = np.r_[rhs, -w.T @ rhs]
    left = link.numpy()
    right = bound.numpy() + metric.numpy() / chi
    base = np.block([[air, factor * left], [factor * left.T, -factor * right]])
    x = np.linalg.solve(base, load)
    z = 1 / (load @ x)
    x *= z
    p = x[tube.n :]
    j = x[: tube.n] - w @ p
    fixed = 2 * factor * (j @ drop @ p)
    hidden = -factor * (j @ gain @ j)
    estimate = -factor * chi * (j @ (uniform @ j))
    # The increment to the stationary form after elimination is
    # jηk [Jᵀ gain J - 2 Jᵀ drop p] evaluated at J=H-Wp.
    cross = -drop - gain @ w
    correction = np.block([[gain, cross], [cross.T, w.T @ drop - cross.T @ w]])
    changed = base + factor * correction
    trial = np.linalg.solve(changed, load)
    result = 1 / (load @ trial)
    np.testing.assert_allclose(
        -factor * (x @ correction @ x), fixed + hidden, rtol=1e-8, atol=1e-12
    )
    row = dict(grid=grid)
    for field, value in (
        ("routed", z),
        ("fixed", fixed),
        ("hidden", hidden),
        ("variance", estimate),
        ("corrected", result),
    ):
        row[field + "_R"] = value.real
        row[field + "_X"] = value.imag
    return row


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    torch.set_num_threads(1)
    with args.output.open("w", newline="") as stream:
        writer = None
        for grid in ("edge", "close"):
            row = measure(grid)
            if writer is None:
                writer = csv.DictWriter(stream, fieldnames=row.keys(), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            stream.flush()
