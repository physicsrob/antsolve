"""Surface-current check at x=10 mm, z=250 mm across the transparent face."""

import csv
import sys

import numpy as np
from numpy.polynomial.legendre import legint, legvander
from scipy import linalg
from scipy.special import roots_legendre

from ..ilic.wire import point_matrix
from .model import WIRE, K, DEGREE, arms
from .study import problem

HEIGHT = 0.25
HALF_WIDTH = 0.01


def currents(coeff, z):
    u = 2 * np.abs(np.asarray(z)) / WIRE.half_length_m - 1
    return legvander(u, DEGREE) @ (arms() @ coeff)


def actual(i, order):
    """Integrate -Hy from the wire directly. Half the strip suffices by symmetry."""
    a = WIRE.radius_m
    phi = np.arange(order) * 2 * np.pi / order
    dx = HALF_WIDTH - a * np.cos(phi)
    t, w = roots_legendre(order)
    y = HALF_WIDTH * (1 + t[:, None, None]) / 2
    cuts = np.array([-0.5, 0.0, 0.2, 0.24, HEIGHT, 0.26, 0.3, 0.5])
    h = np.diff(cuts)[:, None] / 2
    z = (cuts[:-1, None] + (1 + t) * h).ravel()
    moment = (h * w).ravel() * currents(i, z)
    r = np.sqrt(dx**2 + (y - a * np.sin(phi)) ** 2 + ((HEIGHT - z)[:, None]) ** 2)
    kernel = dx * (1 + 1j * K * r) * np.exp(-1j * K * r) / (4 * np.pi * r**3)
    field = kernel.mean(-1) @ moment
    return -HALF_WIDTH * (w @ field) / currents(i, [HEIGHT])[0]


def strip(a, q):
    """Signed axial equivalent current on the near face across ±10 mm."""
    _, y, z = a.axes
    p = a.p
    integral = legint(np.eye(p), axis=0)
    t = 2 * (np.clip(HALF_WIDTH, y[:-1], y[1:]) - y[:-1]) / np.diff(y) - 1
    nodes = legvander(t, p) - legvander([-1], p)
    wy = ((nodes @ integral) * np.diff(y)[:, None] / 2).ravel()
    iz = np.searchsorted(z, HEIGHT) - 1
    h = z[iz + 1] - z[iz]
    wz = legvander([2 * (HEIGHT - z[iz]) / h - 1], p)[0]
    g = a.j.pieces[1]
    assert g.component == 2 and g.ids[0][0] == -2
    coeff = (g.matrix @ q[: a.j.n]).reshape(len(wy), len(z) - 1, p + 1)
    return 2 * wy @ coeff[:, iz] @ wz


def rows():
    v = (-1.0) ** np.arange(DEGREE)
    i = np.linalg.solve(point_matrix(WIRE, DEGREE, 32768), v)
    reference = actual(i, 22)
    assert abs(reference - actual(i, 14)) < 1e-8
    for label in (
        "uniform",
        "uniform-x",
        "uniform-y",
        "uniform-z",
        "local-y",
        "local-y4",
        "refined",
    ):
        a = problem(label)
        d = a.medium(1.0)
        # Restrict only the dielectric equations. Keep the same bare wire current.
        q = linalg.lu_solve(linalg.lu_factor(d.T, overwrite_a=True), a.rhs @ i / 2.0, trans=1)
        calculated = strip(a, q) / currents(i, [HEIGHT])[0]
        yield dict(
            case=label,
            first_y_mm=1000 * a.axes[1][1],
            exact_real=reference.real,
            exact_imag=reference.imag,
            real=calculated.real,
            imag=calculated.imag,
            relative=abs(calculated / reference - 1),
        )


if __name__ == "__main__":
    writer = None
    for row in rows():
        if writer is None:
            writer = csv.DictWriter(sys.stdout, row, lineterminator="\n")
            writer.writeheader()
        writer.writerow({k: f"{v:.11g}" if isinstance(v, float) else v for k, v in row.items()})
        sys.stdout.flush()
