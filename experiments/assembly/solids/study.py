"""Check both exterior transmission blocks and their rigid translation slopes."""

import csv
from dataclasses import replace
from pathlib import Path

import numpy as np

from antsolve.solvers.joint.coupling import mutual
from antsolve.solvers.joint.solid import cube
from antsolve.solvers.joint.types import ETA, K_PER_HZ
from tests.joint.fixtures import tetrahedron


def samples(surface, n):
    """Weighted signed basis currents, sampled on an unsplit triangle."""
    nodes, weights = np.polynomial.legendre.leggauss(n)
    a, b = np.meshgrid((nodes + 1) / 2, (nodes + 1) / 2)
    bary = np.stack((1 - a, (1 - b) * a, b * a), axis=-1).reshape(-1, 3)
    # Collapse onto the first vertex. The Jacobian is a, and the basis
    # carries 1/(2 area), leaving unit-square Gauss weights times a.
    w = (np.outer(weights, weights) * a / 4).ravel()
    x = bary @ surface.xyz
    j = np.zeros((3, surface.n, len(x), len(w)))
    for face, edges in enumerate(surface.mapping):
        for vertex, edge in zip(surface.xyz[face], edges):
            j[:, abs(edge) - 1, face] = np.sign(edge) * w * (x[face] - vertex).T
    return x.reshape(-1, 3), j.reshape(3, surface.n, -1)


def dyadic(target, source, k, shift):
    """Strong-form electric dipole dyad and curl, integrated against all tests."""
    x, t = target
    y, s = source
    d = x[:, None] - y + shift
    r = np.linalg.norm(d, axis=-1)
    u = k * r
    g = np.exp(-1j * u) / (4 * np.pi * r)
    h = -(1 + 1j * u) * g / r**2
    q = (3 + 3j * u - u**2) * g / r**4
    electric = np.zeros((t.shape[1], s.shape[1]), dtype=complex)
    magnetic = np.zeros_like(electric)
    # -E = j eta/k [k² G I + Hess(G)] J, -eta H = -eta grad(G) cross J.
    for i in range(3):
        for j in range(3):
            part = q * d[..., i] * d[..., j]
            if i == j:
                part += k**2 * g + h
            electric += t[i] @ part @ s[j].T
    for i, j, axis in [(0, 1, 2), (1, 2, 0), (2, 0, 1)]:
        part = h * d[..., axis]
        magnetic += t[i] @ part @ s[j].T - t[j] @ part @ s[i].T
    electric *= 1j * ETA / k
    magnetic *= ETA
    return np.block([[electric, -magnetic], [magnetic, electric]])


def direct(target, source, k, shift, n, step):
    x, y = samples(target, n), samples(source, n)

    def at(offset):
        return dyadic(x, y, k, offset)

    slopes = [(at(shift + h) - at(shift - h)) / (2 * step) for h in step * np.eye(3)]
    return np.stack([at(shift), *slopes])


def installed(target, source, k, shift, order):
    def block(derivative):
        return mutual(
            target,
            source,
            k,
            shift,
            order=order,
            dielectric=True,
            source_dielectric=True,
            derivative=derivative,
        )

    return np.stack([block(False), *block(True)])


def checks():
    a, b = tetrahedron(), tetrahedron()
    b = replace(b, points=b.points * np.array([0.7, 0.5, 0.6]))
    shift = np.array([0.19, -0.21, 1.65])
    coarse = direct(a, b, 2.0, shift, 8, 5e-5)
    fine = direct(a, b, 2.0, shift, 10, 2.5e-5)
    yield "tetrahedra_direct_refinement", coarse, fine
    yield "tetrahedra_order6_vs_direct", installed(a, b, 2.0, shift, 6), fine

    # Deliberately use the coarsest closed cube so a panel spans four
    # times the air gap. These are integration tests on a fixed mesh.
    body = cube([0, 0, 0], 0.08, 1)
    shift = np.array([0, 0, 0.1])
    k = 299792458 * K_PER_HZ
    default = installed(body, body, k, shift, 6)
    higher = installed(body, body, k, shift, 8)
    fine = installed(body, body, k, shift, 9)
    yield "cubes_order6_vs_9", default, fine
    yield "cubes_order8_vs_9", higher, fine
    reverse = installed(body, body, k, -shift, 6)
    reverse[1:] *= -1
    reverse[:, : body.n, body.n :] *= -1
    reverse[:, body.n :, : body.n] *= -1
    yield "cubes_reciprocity", default, reverse.swapaxes(-2, -1)


def main():
    rows = [["check", "quantity", "block", "reference_norm", "difference_norm"]]
    for check, actual, reference in checks():
        for quantity, a, b in zip(("matrix", "dx", "dy", "dz"), actual, reference):
            for test, x, y in zip(("E", "H"), np.vsplit(a, 2), np.vsplit(b, 2)):
                for source, p, q in zip(("J", "M"), np.hsplit(x, 2), np.hsplit(y, 2)):
                    rows.append(
                        [check, quantity, test + source, np.linalg.norm(q), np.linalg.norm(p - q)]
                    )
    with Path(__file__).with_name("checks.csv").open("w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(rows)


if __name__ == "__main__":
    main()
