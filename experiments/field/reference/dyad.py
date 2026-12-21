"""Spatial point-source reflection for the elevated doublet.

The singular perfect image stays analytic. Tabulate the regular remainder
and its two derivatives from the Bessel-reduced Sommerfeld integrals.
"""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy.interpolate import RectBivariateSpline

from experiments.assembly.wirecheck.mast import K
from experiments.assembly.wirecheck.tables import ETA
from experiments.physics.earth import kernel

EPS = 13 - 1j * 59.96 * (299.8 / 7.1) * 0.005
SCALE = ETA * K**2 / (4 * np.pi)


@dataclass(frozen=True)
class Rule:
    radial: int = 16
    tail: int = 38
    height: int = 96
    ratio: int = 40


class Table:
    def __init__(self, rule):
        self.s = np.linspace(np.log(0.25), np.log(5.5), rule.height + 1)
        self.t = np.linspace(0, 0.72, rule.ratio + 1)
        a = np.exp(self.s[:, None])
        b = a * self.t
        data = kernel.residual(a, b, EPS, cutoff=rule.tail / a.min(), order=rule.radial, scale=None)
        self.splines = [
            [
                [RectBivariateSpline(self.s, self.t, part, kx=5, ky=5) for part in (v.real, v.imag)]
                for v in np.moveaxis(data[:, :, row, :], 2, 0)
            ]
            for row in range(3)
        ]

    def evaluate(self, a, b, row):
        s = np.log(a)
        t = b / a
        if s.min() < self.s[0] or s.max() > self.s[-1] or t.min() < 0 or t.max() > self.t[-1]:
            raise ValueError("point outside this antenna's Sommerfeld table")
        output = np.empty((*s.shape, 4), complex)
        for i, (real, imag) in enumerate(self.splines[row]):
            output[..., i] = real.ev(s, t) + 1j * imag.ev(s, t)
        return output


@lru_cache(maxsize=4)
def table(rule=Rule()):
    return Table(rule)


def direct(a, b):
    """Point control with a second asymptotic subtraction and different quadrature."""
    gamma = (EPS - 1) / (EPS + 1)
    return gamma * kernel.image(a, b) + kernel.residual(
        a, b, EPS, cutoff=46 / np.min(a), order=22, scale=1.0
    )


def dyadic(target, source, *, lookup, diff=None):
    """Cartesian reaction on targets by sources, normalized in Ω per square metre.

    Height shifts both bodies vertically. Gap shifts only the target support
    towards positive y. Use that derivative only for distinct horizontal points.
    """
    x, y = (target[:, None, :2] - source[None, :, :2]).transpose(2, 0, 1)
    r = np.hypot(x, y)
    a = K * (target[:, None, 2] + source[None, :, 2])
    b = K * r
    image = kernel.image(a, b)

    def radial(row):
        f = image[..., row, :]
        if lookup is not None:
            f = f * ((EPS - 1) / (EPS + 1)) + lookup.evaluate(a, b, row)
        return f

    c = x / np.where(r > 0, r, 1)
    s = y / np.where(r > 0, r, 1)
    if diff is None:
        components = radial(0)
    elif diff == "height":
        components = 2 * K * radial(1)
    elif diff == "gap":
        if r.min() <= 0:
            raise ValueError("the two separated objects must be horizontally distinct")
        components = K * s[..., None] * radial(2)
    else:
        raise ValueError(diff)
    rr, tt, zz, rz = np.moveaxis(components, -1, 0)
    xx = tt + (rr - tt) * c * c
    yy = tt + (rr - tt) * s * s
    xy = (rr - tt) * c * s
    xz = rz * c
    yz = rz * s
    if diff == "gap":
        # The source-to-target radial basis rotates as the support moves.
        dc = -c * s / r
        ds = c * c / r
        rr, tt, _, rz = np.moveaxis(radial(0), -1, 0)
        xx += 2 * (rr - tt) * c * dc
        yy += 2 * (rr - tt) * s * ds
        xy += (rr - tt) * (c * ds + s * dc)
        xz += rz * dc
        yz += rz * ds
    out = np.empty((len(target), 3, len(source), 3), complex)
    out[:, 0, :, 0] = xx
    out[:, 0, :, 1] = out[:, 1, :, 0] = xy
    out[:, 1, :, 1] = yy
    out[:, 2, :, 2] = zz
    out[:, 0, :, 2] = xz
    out[:, 1, :, 2] = yz
    out[:, 2, :, 0] = -xz
    out[:, 2, :, 1] = -yz
    out *= SCALE
    return out.reshape(3 * len(target), 3 * len(source))
