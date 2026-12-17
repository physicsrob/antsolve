"""Check the reference curve in Burke §4.2, independent of any NEC engine.

Optional SciPy diagnostic. This implements the published *test* for one
quasistatic loop. It is not a general ground model or a solver dependency.
"""

import json
import math
from math import pi

import numpy as np
from scipy.special import ellipe, ellipk, ellipkm1, j1, roots_legendre

KA = 0.05
WIRE_RADIUS_LAMBDA = 1e-6
LOOP_RADIUS_LAMBDA = KA / (2 * pi)
B0 = WIRE_RADIUS_LAMBDA / LOOP_RADIUS_LAMBDA
# epsilon_r = 16 - j160. In the quasistatic approximation only the
# conductivity term occurs. 2 A² = sigma mu_0 omega a² = 160 (ka)².
TWO_A_SQUARED = 160 * KA**2
ETA = (4e-7 * pi) * 299.8e6
HEIGHTS = (1.0, 0.1, 0.01, 0.001, 0.0001, 0.00001)


def primary(b):
    """Return eqs. (4), (5), then a deliberate k-as-m negative control."""
    if not math.isfinite(b) or b <= 0:
        raise ValueError("Positive radius ratio required")
    k = 2 / math.sqrt(b * b + 4)
    m = k * k
    # ellipkm1 takes 1-m. Form this complement without cancellation.
    p4 = 2 / k * ((1 - m / 2) * ellipkm1(b * b / (4 + b * b)) - ellipe(m))
    q = -4 / (b * b)
    p5 = (2 + b * b) / b * ellipk(q) - b * ellipe(q)
    wrong = 2 / k * ((1 - m / 2) * ellipk(k) - ellipe(k))
    return p4, p5, wrong


def bessel_integral(b, order, secondary=False):
    """Burke eq. (2) or (3). Integrate in panels resolving oscillation and decay."""
    nodes, weights = roots_legendre(order)
    width = min(pi, 4 / b)
    count = math.ceil(40 / b / width)
    total = 0
    for start in range(0, count, 512):
        edges = np.arange(start, min(start + 512, count))
        x = width * (edges[:, None] + 0.5 * (1 + nodes))
        y = j1(x) ** 2 * np.exp(-b * x)
        if secondary:
            # Rationalized (x - sqrt)/(x + sqrt) avoids cancellation at large x.
            root = np.sqrt(x**2 + 1j * TWO_A_SQUARED)
            y = y * (-1j * TWO_A_SQUARED / (x + root) ** 2)
        total += np.sum(y * weights)
    return total * (0.5 * width * pi)


def audit():
    p4, p5, wrong = primary(B0)
    direct = bessel_integral(B0, 20)
    max_error = max(abs(direct - p4), abs(direct - p5), abs(direct - bessel_integral(B0, 12)))
    radiation_ohm = 320 * pi**6 * LOOP_RADIUS_LAMBDA**4
    rows = []
    for height in HEIGHTS:
        b = B0 + 2 * height / LOOP_RADIUS_LAMBDA
        secondary = bessel_integral(b, 48, True)
        max_error = max(max_error, abs(secondary - bessel_integral(b, 32, True)))
        z = 1j * ETA * KA * (direct + secondary) + radiation_ohm
        rows.append(
            dict(
                height_lambda=height,
                R_ohm=z.real,
                X_ohm=z.imag,
                X_control_wrong_parameter_ohm=z.imag + ETA * KA * (wrong - direct),
            )
        )
    if max_error > 1e-10:
        raise ArithmeticError("Loop reference quadrature or convention check failed")
    return dict(
        b0=B0,
        primary_eq_2=direct,
        primary_eq_4=p4,
        primary_eq_5=p5,
        primary_control_wrong_parameter=wrong,
        max_dimensionless_difference=max_error,
        points=rows,
    )


if __name__ == "__main__":
    print(json.dumps(audit(), indent=2, allow_nan=False))
