"""Sensitivity to replacing an independent coplanar launch segment at each port."""

import numpy as np

from .compare import GRID, HERE, blocks, receive, through

FR4 = 4.55 * (1 - 0.0175j)


def _agm(x):
    """Arithmetic-geometric mean of 1 and x for the two elliptic integrals."""
    a, b = np.ones_like(x), x
    for _ in range(12):
        a, b = (a + b) / 2, np.sqrt(a * b)
    return a


def _ratio(k):
    """K(k)/K(k') using the modulus convention, including tiny k."""
    return _agm(k) / _agm(np.sqrt(1 - k * k))


def line(t, er):
    """Quasistatic index and impedance in ohms for a local 2.5 mm strip."""
    a, h = 1.25, 1.6
    b = 1.5 + 36 * np.expm1(4 * t) / np.expm1(4)
    r = _ratio(a / b)
    k1 = np.sinh(np.pi * a / (2 * h)) / np.sinh(np.pi * b / (2 * h))
    index = np.sqrt(1 + 0.5 * (er - 1) * _ratio(k1) / r)
    return index, 376.73 / (4 * r * index)


def taper(hz, length_fraction, er, steps):
    """Chain matrix taking [V, 50 I] at the cut to the drive end."""
    t = (np.arange(steps) + 0.5) * length_fraction / steps
    index, z = line(t, er)
    angle = (6.283185308 * hz[:, None] / 299.8e6) * (0.125 * length_fraction / steps) * index
    c, js = np.cos(angle), 1j * np.sin(angle)
    pieces = np.array([[c, js * z / 50], [js * 50 / z, c]]).transpose(3, 2, 0, 1)
    result = np.eye(2)
    for matrix in pieces:
        result = result @ matrix
    return result


def replace(s, hz, length_fraction, er=FR4, steps=128):
    """Replace each taper in isolation, then resolve all terminal reflections."""
    air = taper(hz, length_fraction, 1.0, steps)
    loaded = taper(hz, length_fraction, er, steps)
    transform = loaded @ np.linalg.inv(air)
    unit = np.eye(s.shape[-1])
    v, ri = unit + s, unit - s
    (a, b), (c, d) = transform.transpose(1, 2, 0)[..., None, None]
    voltage, current = a * v + b * ri, c * v + d * ri
    return (voltage - current) @ np.linalg.inv(voltage + current)


def report(nominal, measurements):
    hz = 50e6 + GRID * (15e9 - 50e6) / 1600
    for n in (2, 3):
        air = blocks(nominal, n, GRID)
        estimates = blocks(measurements, n, GRID, measured=True)
        for fraction in (0.0, 0.5, 1.0):
            matrix = replace(air, hz, fraction)
            np.testing.assert_allclose(replace(air, hz, fraction, 1.0), air, atol=1e-13, rtol=0)
            h = through(matrix)
            c, d, level = receive(h)
            refined = replace(air, hz, fraction, steps=256)
            change = abs(matrix - refined).max()
            print(f"  {fraction:.0%} of taper, max step change in S {change:.3g}")
            for side, m in zip(("forward", "reciprocal"), estimates, strict=True):
                cm, dm, db = receive(m)
                errors = (h - m, d - dm, c / d - cm / dm, cm / dm)
                if n == 3:
                    errors += (level - db,)
                print(
                    f"    {side} MAE H, d, c/d, zero" + (", dB" if n == 3 else ""),
                    *[f"{abs(v).mean():.6g}" for v in errors],
                )


if __name__ == "__main__":

    def read(name):
        return np.loadtxt(HERE / f"{name}.csv", delimiter=",", skiprows=1)

    report(read("nominal"), read("measurements"))
