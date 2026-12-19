"""Independent first derivatives of all nine entries. NumPy extended precision.

Use the weak formulation with explicit signed point charges. Differentiate
the integrand at fixed fractions of each segment. The locations chosen by the
quadrature algorithm have no role in these derivatives.
"""

from fractions import Fraction

import numpy as np

from .score_wire import fixtures
from .wire_reference import basis, dbasis, gauss, outer, real, vec

NAMES = ("dx", "dy", "dz", "rx", "ry", "rz", "sx", "sy", "sz", "S", "T", "a")


def _samples(delta, u, v, S, T, radius, order):
    """Flatten all quadrature samples including the two ends on each axis."""
    s, ds = outer(delta, u, v, S, T, radius, order)
    s, ds = np.r_[s, -S, S], np.r_[ds, real(0), real(0)]
    end = np.zeros_like(s)
    end[-2:] = [1, -1]
    start = delta + s[:, None] * u
    center = start @ v
    perp = start - center[:, None] * v
    b = np.sqrt(radius**2 + (perp**2).sum(-1))
    lo, hi = np.arcsinh((-T - center) / b), np.arcsinh((T - center) / b)
    count = np.maximum(1, np.ceil(hi - lo)).astype(int)
    idx = np.arange(len(s))
    i = idx.repeat(count)
    panel = np.arange(len(i)) - (count.cumsum() - count)[i]
    h = (hi - lo) / (2 * count)
    x, w = gauss(order)
    y = lo[i, None] + h[i, None] * (2 * panel[:, None] + 1 + x)
    t = center[i, None] + b[i, None] * np.sinh(y)
    dt = b[i, None] * np.cosh(y) * h[i, None] * w
    rows = np.r_[i.repeat(order), idx, idx]
    signs = np.r_[np.ones_like(s), -np.ones_like(s)]
    charges = np.r_[np.zeros(t.size, dtype=real), signs]
    t = np.r_[t.ravel(), -T * signs]
    dt = np.r_[dt.ravel(), np.zeros_like(signs)]
    return (s[rows], ds[rows], end[rows]), (t, dt, charges)


def _shapes(x, dx, sign, length, derivatives):
    shape, slope = basis(x), dbasis(x)
    current = shape * dx[:, None]
    charge = slope * dx[:, None] + shape * sign[:, None]
    if not derivatives:
        return current, charge
    second = np.stack((np.zeros_like(x), -np.sin(x), -np.cos(x)), axis=-1)
    speed = (x / length)[:, None]
    dc = current / length + slope * speed * dx[:, None]
    dq = (slope / length + second * speed) * dx[:, None] + slope * speed * sign[:, None]
    return current, charge, dc, dq


def _exact_corner(d, s, u, t, v):
    """Compute the separation of point charges before rounding any product.

    A tiny displacement at a contact appears divided by a**3 in a kernel
    derivative. Keep the binary inputs as exact rationals through both sums.
    """

    def exact(x):
        return Fraction(*x.as_integer_ratio())

    def coordinate(z, a, b):
        y = exact(z) + exact(s) * exact(a) - exact(t) * exact(b)
        return real(str(y.numerator)) / real(str(y.denominator))

    return [coordinate(*row) for row in zip(d, u, v, strict=True)]


def reference(delta, u, v, S, T, a, *, order=16, derivatives=True):
    """Ordered matrix followed by derivatives in NAMES order.

    r and s denote receiver and source rotations about the specified Cartesian
    axis, in radians. Keep both centers fixed when rotating or changing lengths.
    """
    delta, u, v = map(vec, (delta, u, v))
    S, T, a = map(real, (S, T, a))
    receiver, source = _samples(delta, u, v, S, T, a, order)
    fs, qs, *left = _shapes(*receiver, S, derivatives)
    ft, qt, *right = _shapes(*source, T, derivatives)
    s, t = receiver[0], source[0]
    d = delta + s[:, None] * u - t[:, None] * v
    if derivatives:
        for k in np.flatnonzero(receiver[2] * source[2]):
            d[k] = _exact_corner(delta, s[k], u, t[k], v)
    r = np.sqrt(a * a + (d * d).sum(-1))
    p = u @ v
    G = np.exp(-1j * r) / r

    def weak(kernel, f=fs, df=qs, g=ft, dg=qt):
        return p * (f.T @ (kernel[:, None] * g)) - df.T @ (kernel[:, None] * dg)

    value = weak(G)
    if not derivatives:
        return value
    phi = -(1 + 1j * r) * G / r**2
    free = fs.T @ (G[:, None] * ft)
    grad = [weak(phi * x) for x in d.T]
    for du in np.cross(np.eye(3, dtype=real), u):
        grad.append((du @ v) * free + weak(phi * s * (d @ du)))
    for dv in np.cross(np.eye(3, dtype=real), v):
        grad.append((u @ dv) * free - weak(phi * t * (d @ dv)))
    grad.append(weak(phi * (s / S) * (d @ u)) + weak(G, *left))
    grad.append(weak(-phi * (t / T) * (d @ v)) + weak(G, fs, qs, *right))
    grad.append(weak(a * phi))
    return value, np.stack(grad)


def stress():
    """Both sides of every distance transition and additional scale checks."""
    for ratio in (0.04, 0.14, 0.30, 0.50):
        for sign in (-1, 1):
            z = np.sqrt((0.11 / (ratio * (1 + sign * 1e-10)) + 0.06) ** 2 - 0.001**2)
            for name, v in (("axial", [0, 0, 1]), ("skew", [0.48, 0.64, -0.6])):
                label = f"{name}-{ratio}-{'inside' if sign < 0 else 'outside'}"
                yield label, dict(delta=[0, 0, z], u=[0, 0, 1], v=v, S=0.11, T=0.06, a=0.001)
    for name, delta, S, T, a, v in (
        ("very-short", [0.0, 0.0, 0.0], 0.000744, 0.000744, 0.000149, [0, 0, 1]),
        ("unequal", [0.0003, 0.00037, 0.03], 0.1, 0.0000744, 0.0001, [0, 0, 1]),
        ("long-parallel", [0.03, 0.1, 1.1], 1.93, 1.2, 0.00002, [0, 0, 1]),
        ("long-skew", [0.03, 0.1, 1.1], 1.93, 1.2, 0.00002, [0.48, 0.64, -0.6]),
        ("distant-axis", [0, 0, 27.2], 0.08, 0.08, 0.001, [0, 0, 1]),
    ):
        yield name, dict(delta=delta, S=S, T=T, a=a, u=[0, 0, 1], v=v)


def data():
    """Full geometry suite, independent of tensor and solver libraries."""
    return [(name, {k: v for k, v in p.items() if k != "w"}) for name, p, _ in fixtures()] + list(
        stress()
    )


def _converged(name, inputs):
    if np.finfo(real).nmant < 63:
        raise RuntimeError("The derivative audit needs extended precision NumPy.")
    m, der = reference(**inputs, order=20)
    low, coarse = reference(**inputs, order=14)
    norm = np.maximum(1, abs(der).max(axis=(1, 2)))
    drift = (abs(der - coarse).max(axis=(1, 2)) / norm).max()
    if not (
        np.isfinite(m).all()
        and np.isfinite(der).all()
        and drift <= 1e-10
        and abs(low - m).max() <= 2e-11
    ):
        raise ArithmeticError(f"{name} reference requires higher order")
    return m, der


def audit(jacobians):
    """Return worst entry errors per matrix, per derivative and per case."""
    cases = data()
    values, jac = jacobians([p for _, p in cases])
    values, jac = np.asarray(values), np.asarray(jac)
    if values.shape != (len(cases), 3, 3) or jac.shape != (len(cases), len(NAMES), 3, 3):
        raise ValueError("one matrix and one matrix per derivative required for each case")
    if not (np.isfinite(values).all() and np.isfinite(jac).all()):
        raise ArithmeticError("non-finite interaction or derivative")
    for i, (name, p) in enumerate(cases):
        m, der = _converged(name, p)
        error = abs(der - jac[i]).max(axis=(1, 2))
        scaled = error / np.maximum(1, abs(der).max(axis=(1, 2)))
        yield (
            name,
            float(abs(m - values[i]).max()),
            float(error.max()),
            NAMES[scaled.argmax()],
            float(scaled.max()),
        )


def export(path):
    """Freeze all inputs, values and partials as portable double-precision arrays."""
    cases = data()
    inputs = {
        k: np.array([p[k] for _, p in cases], dtype=float)
        for k in ("delta", "u", "v", "S", "T", "a")
    }
    m, der = zip(*(_converged(name, p) for name, p in cases))
    np.savez_compressed(
        path,
        labels=[name for name, _ in cases],
        axes=NAMES,
        **inputs,
        M=np.array(m, dtype=complex),
        dM=np.array(der, dtype=complex),
    )


if __name__ == "__main__":
    from argparse import ArgumentParser

    parser = ArgumentParser(description=__doc__)
    parser.add_argument("path", help="output .npz file")
    export(parser.parse_args().path)
