"""Additional controls using the triangle models and an infinite image plane."""

from types import SimpleNamespace

import numpy as np

from ...bends import facets, rwg
from ..coupled import pair
from ..plate import model as faceted
from ..plate.study import power


def mixed(focus):
    """Reproduce a row of reflector/gap.py and isolate the vector potential."""
    from ..reflector import model, study

    m = model.assemble(plate=16, focus=focus, separation=0.015, mutual_order=10)
    x = m.solve()
    z = 1 / (m.v @ x)
    samples = m.line.samples(m.k, 10)
    samples[..., 12:] = 0  # zero only the divergence in this diagnostic
    line = SimpleNamespace(samples=lambda k, q: samples, trial=m.line.trial)
    c = model.mutual(m.k, line, m.sheet, 10, motion=[-1, 0, 0])
    vector = 2 * z**2 * x[: m.nwire] @ c @ x[m.nwire :]
    slope = study.spacing(m, False, 10)
    return z, slope, vector, slope - vector


def triangle(focus, h, *, level=1, sides=8):
    """Complete all-triangle reassembly and solve at both displaced positions."""
    tube = facets.straight(level=level, around=sides)
    p, t = faceted.square(16)
    if focus:
        p[:, 1] *= abs(p[:, 1]) / 0.25
    shifts, errors = [], []
    for gap in (0.015 - h, 0.015 + h):
        p[:, 0] = -gap
        mesh = facets.Mesh(
            np.vstack((tube.points, p)),
            np.vstack((tube.triangles, t + len(tube.points))),
            np.vstack((tube.drive, np.zeros((len(t), 3)))),
        )
        k, inc, z, v = rwg.equation(mesh, order=12, degree=6)
        m = faceted.Metal(mesh, inc, z, v, k, len(v) - (3 * 16**2 - 2 * 16), len(tube.triangles))
        x = m.solve()
        shifts.append(1 / (v @ x))
        accepted, radiated = power(m, x)
        errors.append(abs(radiated / accepted - 1))
        del z, m
    return *shifts, (shifts[1] - shifts[0]) / (2 * h), max(errors)


def image(n, m):
    """A different reflector, by the electric image of the entire driven tube."""
    case = pair.Pair(15, 0.5, 0.001, 299792458)
    direct, slope = [pair.moments(case, n, m, -1, derivative=b) for b in (False, True)]
    s = pair.solve(direct, [0.5 / 21], derivative=slope)[0]
    return 1 / s.y, -s.derivative / s.y**2 / case.radius
