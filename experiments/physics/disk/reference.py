"""Series and flat-patch controls, with unit k in radians per metre."""

from math import pi

import numpy as np
from scipy.special import jv
import torch

from antsolve.kernels.incident import PlaneWave
from antsolve.kernels.profile import NEC2
from antsolve.model import Patch
from antsolve.solvers.api import DefaultSolver
from antsolve.solvers.problem import Conditions, Sampling, Wires
from ...bends import fields

# Anthonissen & Boersma, EUT Report 95-WSK-01, eq. (4.85).
# Table 4.1 gives normalized coefficients of x**4 to x**22.
_EXACT = (128 / (27 * pi**2)) * np.array(
    [
        1,
        22 / 25,
        7312 / 18375,
        -64 / (81 * pi**2) + 60224 / 496125,
        -2464 / (2025 * pi**2) + 35048192 / 1260653625,
        -477152 / (496125 * pi**2) + 1074505984 / 213050462625,
        4096 / (6561 * pi**4) - 866102528 / (1674421875 * pi**2) + 7165401088 / 9587270818125,
        45056 / (32805 * pi**4)
        - 10518751249408 / (49638236484375 * pi**2)
        + 3838104543232 / 41560818996571875,
        310123264 / (200930625 * pi**4)
        - 1623120103424 / (23109812578125 * pi**2)
        + 1594679901356032 / 165038012235386915625,
        -262144 / (531441 * pi**6)
        + 479139075584 / (406884515625 * pi**4)
        - 1952093212715159552 / (99886179427487578125 * pi**2)
        + 600919849172992 / 693159651388625045625,
    ]
)
# Table 4.2 gives ordinary coefficients. Only x**24 onward are rounded.
COEFFICIENTS = np.r_[
    _EXACT,
    2.44195e-3,
    5.15600e-4,
    -3.70006e-4,
    -4.73979e-4,
    -2.71167e-4,
    -6.96125e-5,
    3.08721e-5,
    4.82181e-5,
    2.97929e-5,
    8.90612e-6,
]


def series(x, terms=20):
    """Q and dQ/dx. Multiply the second result by k for a general dQ/da."""
    if not 0 < x <= 0.6 or not 1 <= terms <= 20:
        raise ValueError("run in the reference window")
    p = 2 * np.arange(2, 2 + terms)
    contributions = COEFFICIENTS[:terms] * x**p
    return contributions.sum(), contributions @ p / x


def uniform(x):
    """Continuum limit of NEC patches for this sheet, retaining NEC constants."""
    mu, w = np.polynomial.legendre.leggauss(16)
    t = x * np.sqrt(1 - mu**2)
    f = 2 * jv(1, t) / t
    # x f'(x) = -2 J_2(t)
    scale = 2 * pi * NEC2.patch_radiation_scale * NEC2.incident_admittance / NEC2.two_pi
    q = scale**2 * w * (1 + mu**2) * f
    return x**2 * (q @ f), 2 * x * (q @ (f - 2 * jv(2, t)))


def patches(mesh, x, sign=1, solver=DefaultSolver):
    """Illuminate the shipped solver. Each triangular facet gives a center and area."""
    verts = mesh.points[mesh.triangles] * x
    p, q, r = verts.transpose(1, 0, 2)
    area = np.linalg.norm(np.cross(q - p, r - p), axis=1) / 2
    cells = tuple(
        Patch(tuple(center), (1, 0, 0), (0, 1, 0), a, sign)
        for center, a in zip(verts.mean(1), area, strict=True)
    )
    plan = solver().prepare(
        Wires((), (), ()),
        Sampling((), ()),
        NEC2.speed_mhz * 1e6 / NEC2.two_pi,
        conditions=Conditions(patches=cells),
    )
    result = plan.illuminate(PlaneWave(1, 0, 0, 0, 0))
    theta, phi, weight = fields.sphere(10)
    far = result.far_field(torch.from_numpy(theta), torch.from_numpy(phi))
    far = torch.stack(far, dim=-1).numpy()
    j = result.patch_currents_a_per_m.numpy()
    qscat = fields.norm2(far, weight) / (pi * x**2)
    qext = NEC2.eta * (area @ j[:, 0].real) / (pi * x**2)
    return qscat, qext, j, far
