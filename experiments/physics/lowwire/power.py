"""Diagnose the remaining ring power mismatch on the Antsolve free-space matrix."""

import numpy as np
from scipy import special

from ...galerkin import reference as tube
from .solve import matrix, solve
from .spectrum import A, K, dielectric, reflected
from .splines import splines


def check():
    s = splines(12)
    u, w = special.roots_legendre(32)
    sine = np.sqrt(1 - u**2)
    projection = s.basis(K * u)
    scale = tube.ETA * K**2 / (16 * np.pi)

    for name, height in (("stress", 3), ("soil", 1.05)):
        h, eps = height * A, dielectric(name)
        spec = reflected(h, eps, cutoff=2048 if height == 3 else 16384, order=18, step=2)
        basis = s.basis(spec.q)
        (r,) = solve(h, eps, spec, basis, s.own, s.drive, s.radiation)
        c = np.linalg.solve(s.own + matrix(basis, spec.ring[0]), s.drive)
        work = np.vdot(c, s.own @ c).real / 2
        power = scale * w * abs(sine * (c @ projection)) ** 2
        ring_factor = special.j0(K * A * sine)
        line, ring = power.sum(), power @ ring_factor**2
        single_error = (power @ ring_factor - work) / r.accepted
        np.testing.assert_allclose(single_error, 0, atol=1e-9, rtol=0)
        line_error = (line - work) / r.accepted
        ring_error = (ring - work) / r.accepted
        print(name, height, "balance", r.balance, "single", single_error, "line", line_error)
        np.testing.assert_allclose(ring_error, r.balance, atol=1e-9, rtol=0)


if __name__ == "__main__":
    check()
