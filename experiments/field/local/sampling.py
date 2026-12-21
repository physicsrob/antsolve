"""Test sparse interior samples with an analytic correction for the missed seam cores."""

from functools import lru_cache
from math import pi

import numpy as np

from experiments.assembly.route.local.rule import GRIDS, SIDES, STARTS

from .integrate import indicators, profile, span, unresolved
from .modal import _rings, gauss
from .trace import Trace


@lru_cache(maxsize=64)
def correction(width, n):
    """Finite-panel mean minus n-point estimate for each static squared profile.

    The width is dimensionless (panel length over radius). Profile integrals
    are for a single side of a ring. The other endpoint has the same factor.
    """

    def shape(x):
        return (pi * _rings(x, 1.0, 0.0, 0.0, 3, 24, False).real) ** 2

    t, w = gauss(n)
    sampled = w @ shape(width * t)
    # Substitute x=width/u on the unused part of the half-line.
    u, v = gauss(8)
    tail = (v / u**2) @ shape(width / u)
    return profile() / width - tail - sampled


def sparse(trace, panels, n):
    """Measure both tangential components at n interior rings per panel."""
    phi = np.arange(12) * pi / 6
    leg = trace.leg
    t, w = gauss(n)
    z = leg.cuts[panels, None] + leg.lengths[panels, None] * t
    field = trace.evaluate(z.ravel(), phi)
    sampled = (abs(field) ** 2).mean(axis=1)
    omitted = unresolved(field, phi, leg.m)
    amplitudes, _ = indicators(leg, panels)
    change = np.array([correction(length / leg.a, n) for length in leg.lengths[panels]])
    extra = (change * amplitudes).sum(axis=1)
    values = np.hstack((sampled, omitted)).reshape(len(panels), n, 4)
    return (values * w[None, :, None]).sum(axis=1), extra


def observations(state, label):
    """Evaluate sparse checks on the same panels, independently of the dense rules."""
    for side in ("plus", "minus"):
        if label not in GRIDS and side == "minus":
            continue
        trace = Trace(state.currents, state.k, SIDES[side])
        extra = (1.70,) if side == "plus" and label in GRIDS else ()
        for start in (*STARTS, *extra):
            indices = span(trace.leg, start)
            for n in (2, 4, 8):
                sample, correction = sparse(trace, indices, n)
                for panel, (row, change) in enumerate(zip(sample, correction, strict=True)):
                    yield dict(
                        leg=side,
                        start_m=start,
                        panel=panel,
                        rings=n,
                        axial2=row[0],
                        hoop2=row[1],
                        missing_axial2=row[2],
                        missing_hoop2=row[3],
                        add_axial2=change,
                    )
