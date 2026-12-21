"""Single positive-real resonances, graph boxes and errors in both coordinates."""

from dataclasses import dataclass
from functools import lru_cache
from math import pi

import numpy as np
from numpy.polynomial import Polynomial
from scipy.optimize import least_squares

from ..delta.check import wide
from ..delta.curves import HERE, MHZ, read, tracks


PLOTS = ("burke", "miller_burke", "jiao")
MODELS = ("RLC", "RLC+C", "Chu", "Chu+C")
# mS / (pF × electrical length)
K = 2 * pi * MHZ * 1e-3


@dataclass(frozen=True)
class Markers:
    """Each row is G or B at its own x. Values and dy are in mS."""

    imag: np.ndarray
    x: np.ndarray
    y: np.ndarray
    dx: np.ndarray
    dy: np.ndarray

    def subset(self, keep):
        return Markers(*(v[keep] for v in (self.imag, self.x, self.y, self.dx, self.dy)))

    def with_values(self, response):
        return Markers(self.imag, self.x, self.pick(response), self.dx, self.dy)

    def pick(self, z):
        return np.where(self.imag, z.imag, z.real)


def markers(name):
    rows = read(HERE.parent / "fixture" / f"{name}.csv")
    assert all(r["source"] == "measurement" and r["component"] in ("B", "G") for r in rows)
    return Markers(
        np.array([r["component"] == "B" for r in rows]),
        *(
            np.array([float(r[k]) for r in rows])
            for k in ("length_over_lambda", "read_mS", "dx", "dy_mS")
        ),
    )


@lru_cache(maxsize=1)
def nominal():
    return wide(HERE, tracks(HERE)["sheet"])


def simulation(x, case="sheet"):
    """Sample the existing Maxwell sweep or perturb it by one known change."""
    fn = nominal()
    x = np.asarray(x)
    y = np.vectorize(fn, otypes=[complex])(x / (1.015 if case == "axis" else 1))
    if case == "shunt":
        return y + 1j * K * 0.2 * x
    if case == "series":
        return 1 / (1 / y + 0.005)  # kΩ
    assert case in ("sheet", "axis")
    return y


def response(model, x, params, derivatives=False):
    """Evaluate in mS. u is the normalized Laplace variable on the imaginary axis."""
    p, g, q = params[:3]
    c = params[3] if model.endswith("+C") else 0
    a = int(model.startswith("Chu"))
    u, b = 1j * x / p, 1 / q
    num = u * (1 + a * b * u)
    den = 1 + b * u + u * u
    y = g * b * num / den + 1j * K * c * x
    if not derivatives:
        return y
    du = g * b * ((1 + 2 * a * b * u) * den - num * (b + 2 * u)) / den**2
    db = g * (num / den + b * (a * u**2 * den - num * u) / den**2)
    jac = [-u * du / p, b * num / den, -db * b * b]
    if model.endswith("+C"):
        jac.append(1j * K * x)
    return y, jac, 1j * du / p + 1j * K * c


def _positive(poly):
    return sorted(z.real for z in poly.roots() if z.real > 0 and abs(z.imag) < 1e-8)


def polynomials(model, params):
    """Numerators of G and B and their common denominator in t = x / p."""
    p, g, q = params[:3]
    c = params[3] if model.endswith("+C") else 0
    a = int(model.startswith("Chu"))
    t = Polynomial([0, 1])
    d = (1 - t**2) ** 2 + (t / q) ** 2
    real = float(g / q**2) * ((1 - a) * t**2 + a * t**4)
    imag = float(g / q) * t * (1 - t**2 + a * (t / q) ** 2) + float(K * p * c) * t * d
    return real, imag, d


def bounds(model, params, rows):
    """All marker intervals, including any enclosed stationary point."""
    p = params[0]
    y0 = rows.pick(response(model, rows.x - rows.dx, params))
    y1 = rows.pick(response(model, rows.x + rows.dx, params))
    lo, hi = np.minimum(y0, y1), np.maximum(y0, y1)
    extrema = [(False, [peak(model, params)])]
    if rows.imag.any():
        _, b, d = polynomials(model, params)
        extrema.append((True, [p * t for t in _positive(b.deriv() * d - b * d.deriv())]))
    for imag, roots in extrema:
        for root in roots:
            mask = (rows.imag == imag) & (abs(rows.x - root) <= rows.dx)
            value = response(model, root, params)
            ordinate = value.imag if imag else value.real
            lo[mask] = np.minimum(lo[mask], ordinate)
            hi[mask] = np.maximum(hi[mask], ordinate)
    return lo, hi


def peak(model, params):
    p, _, q = params[:3]
    return p / np.sqrt(1 - 0.5 / q**2) if model.startswith("Chu") else p


def features(model, params):
    rg, ib, d = polynomials(model, params)
    p = params[0]
    xpeak = peak(model, params)
    ymax = response(model, xpeak, params).real
    low, high = _positive(rg - float(ymax / 2) * d)
    zeros = [p * t for t in _positive(ib) if ib.deriv()(t) < 0]
    x0 = zeros[0] if zeros else None
    return dict(
        x_peak=xpeak,
        peak_mS=ymax,
        width_fraction=p * (high - low) / xpeak,
        x_zero=x0,
        R_zero_ohm=1000 / response(model, x0, params).real if x0 else None,
    )


def residuals(model, rows, vector, jacobian=False):
    """Joint distances to the curve in graph coordinates, one x adjustment per marker."""
    count = 4 if model.endswith("+C") else 3
    h = vector[count:]
    x = rows.x + rows.dx * h
    if not jacobian:
        pred = rows.pick(response(model, x, vector))
        return np.concatenate(((pred - rows.y) / rows.dy, h))
    _, jac, slope = response(model, x, vector, derivatives=True)
    n = len(h)
    matrix = np.zeros((2 * n, count + n))
    matrix[:n, :count] = (rows.pick(np.asarray(jac)) / rows.dy).T
    i = np.arange(n)
    matrix[i, i + count] = rows.pick(slope) * rows.dx / rows.dy
    matrix[i + n, i + count] = 1
    return matrix


def fit(model, rows, *, starts=((0.410, 16, 7, 0.1), (0.450, 16, 9, 0.2))):
    """Use two fixed starts for every held-out test. No withheld values in the initialization."""
    n = 4 if model.endswith("+C") else 3
    lo = np.r_[[0.36, 5, 2, 0][:n], -np.ones(len(rows.x))]
    hi = np.r_[[0.50, 30, 20, 2][:n], np.ones(len(rows.x))]
    results = []
    for start in starts:
        result = least_squares(
            lambda v: residuals(model, rows, v),
            np.r_[start[:n], np.zeros(len(rows.x))],
            jac=lambda v: residuals(model, rows, v, True),
            bounds=(lo, hi),
            x_scale="jac",
            ftol=1e-10,
            gtol=1e-10,
            xtol=1e-10,
        )
        if not result.success:
            raise ArithmeticError(result.message)
        results.append(result)
    answer = min(results, key=lambda r: r.cost)
    return answer.x[:n], np.sqrt(2 * answer.cost / len(rows.x))
