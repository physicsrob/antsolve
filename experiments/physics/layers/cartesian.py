"""Volume solver on exact layer fractions. Vary only the middle interface."""

import numpy as np

from ..volume.wave import far, plane, powers
from .geometry import fill
from .radial import EPS, RADII, Response


def contrast(cube, rule="tensor", radii=RADII, eps=EPS):
    """Return (relative permittivity - I) and its derivative in 1/m."""
    if cube.h * np.sqrt(3) >= min(np.diff(radii)):
        raise ValueError("reduce the cell size to keep interfaces disjoint")
    f0, _ = fill(cube, radii[0])
    f1, d1 = fill(cube, radii[1])
    f2, _ = fill(cube, radii[2])
    distances = np.linalg.norm(cube.points, axis=1)
    if rule == "snap":
        f1 = (distances < radii[1]).astype(float)
        d1 = np.zeros_like(d1)
    fractions = np.stack((f0, f1 - f0, f2 - f1, 1 - f2), axis=1)
    material = np.asarray((*eps, 1), dtype=complex)
    tangential = fractions @ material
    dt = d1 * (eps[1] - eps[2])
    if rule == "scalar":
        return tangential - 1, dt
    normal = 1 / (fractions @ (1 / material))
    dn = -(normal**2) * d1 * (1 / eps[1] - 1 / eps[2])
    if rule == "arithmetic":
        # Keep the same tensor rule at the core and the outer surface.
        cut = d1 > 0
        normal[cut], dn[cut] = tangential[cut], dt[cut]
    elif rule not in ("tensor", "snap"):
        raise ValueError("unknown interface rule")
    u = cube.points / distances[:, None]

    def project(a, b):
        return a[:, None, None] * np.eye(3) + np.einsum("n,ni,nj->nij", b - a, u, u)

    return project(tangential - 1, normal - 1), project(dt, dn)


def solve(cube, rule="tensor", radii=RADII, eps=EPS, *, angles=12, rtol=1e-10):
    """One forward solve also gives the full complex monostatic shape derivative."""
    inc = plane(cube)
    chi, dchi = contrast(cube, rule, radii, eps)
    m, e = cube.solve(inc, chi, method="fft", rtol=rtol)
    f = far(cube, m, [[0, 0, -1]])[0, 0]
    # Reversed observation launches the same incident wave. No conjugation.
    if dchi.ndim == 3:
        variation = np.einsum("ni,nij,nj", e, dchi, e)
    else:
        variation = dchi @ (e * e).sum(axis=1)
    slope = cube.k**2 * cube.dv * variation / (4 * np.pi)
    scale = 2 * cube.eta / (np.pi * radii[-1] ** 2)
    q = scale * np.array(powers(cube, chi, inc, (m, e), order=angles))
    return Response(*q, f, slope), m


def volume(*args, **kwargs):
    return solve(*args, **kwargs)[0]
