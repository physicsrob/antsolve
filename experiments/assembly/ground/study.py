"""Reproduce the frozen panel study and restricted-current tube control."""

from argparse import ArgumentParser

import numpy as np

from . import replay
from .panels import MEDIA, spatial, weak
from .spectrum import HEIGHT, LENGTH, spectral


def cartesian(order, cutoff):
    """Cartesian Sommerfeld integral with one fixed global mode at 1 A peak."""
    from ...physics.lowwire import solve, spectrum

    h = HEIGHT / LENGTH
    eps = spectrum.dielectric("sea")
    weights = spectrum.reflected(h, eps, order=order, cutoff=cutoff, step=None)
    basis = solve.modes_at(weights.q, 1)
    reflected, log_slope = (solve.matrix(basis, row) for row in weights.ring)
    _, sky, prop = solve.far(h, eps, solve.modes_far(np.ones(1)), order=order)
    evan = (basis * weights.evanescent) @ basis.T
    return dict(
        free=solve.free(1).real,
        reflected=reflected,
        slope=log_slope / HEIGHT,
        sky=np.array([[sky]]),
        prop=np.array([[prop]]),
        evan=evan,
    )


def observations():
    for label, order in (("weak_base", 8), ("weak", 10)):
        free, (z, dz) = weak(order)
        yield "pec", label, dict(free=free, reflected=z, slope=dz)
    for medium, eps in MEDIA.items():
        for label, order, radial, tail in (
            ("spatial_base", 4, 10, 22),
            ("spatial_radial", 4, 14, 32),
            ("spatial", 6, 14, 32),
        ):
            z, dz = spatial(eps, order, radial, tail)
            yield medium, label, dict(reflected=z, slope=dz)
        for label, order, tail, outer in (
            ("spectrum_base", 10, 22, 16),
            ("spectrum_grid", 16, 32, 16),
            ("spectrum", 16, 32, 28),
        ):
            yield medium, label, spectral(eps, order, tail, outer)
    for label, order, cutoff in (("cartesian_base", 10, 512), ("cartesian", 14, 1024)):
        yield "wire", label, cartesian(order, cutoff)
    for label, order, tail in (("spectrum_base", 8, 16), ("spectrum", 12, 24)):
        yield "wire", label, spectral(MEDIA["sea"], order, tail, wire=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh the evidence CSV")
    args = parser.parse_args()
    data = {
        (medium, label, name): tuple(matrix.ravel())
        for medium, label, row in observations()
        for name, matrix in row.items()
    }
    if args.write:
        replay.write(data)
    replay.check(data)
