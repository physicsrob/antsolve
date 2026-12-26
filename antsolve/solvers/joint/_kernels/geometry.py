"""Shared geometry of swept circular conductors.

Vectors are plain tuples (x, y, z). The component helpers also accept complex
components; dot is bilinear (no conjugation), and so are norm2 and norm.
"""

from collections import namedtuple
from math import cos, hypot, sin

import numpy as np
from numba import njit

AXES = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))

# Point p, tangent t and the transverse axes e, f of a cross section.
Frame = namedtuple("Frame", "p t e f")
# Start frame, curvature components u, v along e, f, arc length and section.
Panel = namedtuple("Panel", "start u v length section")


@njit
def read(x):
    if x.shape[0] < 3:
        raise ValueError("vector needs three components")
    return (x[0], x[1], x[2])


@njit
def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2])


@njit
def sub(a, b):
    return (a[0] - b[0], a[1] - b[1], a[2] - b[2])


@njit
def mul(a, factor):
    return (a[0] * factor, a[1] * factor, a[2] * factor)


@njit
def dot(a, b):
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]


@njit
def cross(a, b):
    return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])


@njit
def norm2(a):
    return dot(a, a)


@njit
def norm(a):
    return np.sqrt(norm2(a))


@njit
def unpack(row):
    if row.shape[0] < 16:
        raise ValueError("panel row needs 16 values")
    start = Frame(read(row[0:3]), read(row[3:6]), read(row[6:9]), read(row[9:12]))
    return Panel(start, row[12], row[13], row[14], row[15])


@njit
def bend(panel):
    return hypot(panel.u, panel.v)


@njit
def normal(panel):
    return add(mul(panel.start.e, panel.u), mul(panel.start.f, panel.v))


@njit
def at(panel, s):
    """Frame at arc length s along a straight or circular panel."""
    p, t, e, f = panel.start
    if panel.u == 0 and panel.v == 0:
        return Frame(add(p, mul(t, s)), t, e, f)
    r = 1 / bend(panel)
    b = s / r
    n = mul(normal(panel), r)
    # 2 sin^2(b/2) = 1 - cos(b) without cancellation for small bends.
    sine = sin(b)
    h = sin(0.5 * b)
    dx = add(mul(t, r * sine), mul(n, 2 * r * h * h))
    return Frame(
        add(p, dx),
        add(mul(t, cos(b)), mul(n, sine)),
        sub(e, mul(dx, panel.u)),
        sub(f, mul(dx, panel.v)),
    )


@njit
def shifted(panel, offset):
    p, t, e, f = panel.start
    return Panel(Frame(add(p, offset), t, e, f), panel.u, panel.v, panel.length, panel.section)
