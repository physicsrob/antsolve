"""Analytic two-line field and mesh estimates. Standard library only."""

from math import asinh, atan, degrees, fsum, log, pi, sin, sinh, sqrt, tan


from .edge import end_cuts


EPS = 4 - 0.2j
CENTER = (0.0, 0.301, 2.5)
SIZE = (1.20, 0.15, 2.40)
WIDTH, THICKNESS, HEIGHT = SIZE
FRONT, BACK = (CENTER[1] + side * THICKNESS / 2 for side in (-1, 1))
A = 0.025
# At the nominal position E is 1 V/m on the line x=0 on the near face.
# Hold this factor fixed when moving the material along y.
SCALE = (FRONT - A) * (FRONT + A) / (2 * A)
ETA = 376.73
K_PER_HZ = 6.283185308 / 299.8e6
FREQ = 7.1e6


def xcuts(nx, spacing):
    """Metres along x. Maintain a symmetric grid and exact end positions."""
    width = WIDTH / 2
    d = FRONT - A

    def f(t):
        if spacing == "uniform":
            return width * t
        if spacing in ("center", "graded"):
            return d * sinh(t * asinh(width / d))
        if spacing == "tangent":
            return d * tan(t * atan(width / d))
        if spacing == "edge":
            return width * (t + 0.4 * sin(pi * t) / pi)
        raise ValueError("unknown x spacing")

    return [-width, *(f((2 * i - nx) / nx) for i in range(1, nx)), width]


def intensity(y):
    """Integral of |E|² along x, in V²/m, over the width of the wall."""
    u, v = y - A, y + A
    return (
        2
        * (2 * A * SCALE) ** 2
        / (v * v - u * u)
        * (atan(WIDTH / (2 * u)) / u - atan(WIDTH / (2 * v)) / v)
    )


def reference(hz=FREQ, panels=128):
    """Two material sensitivities and heat slope in the air limit."""
    assert panels % 2 == 0
    step = THICKNESS / panels
    integral = (
        (
            intensity(FRONT)
            + intensity(BACK)
            + fsum((4 if i % 2 else 2) * intensity(FRONT + step * i) for i in range(1, panels))
        )
        * step
        / 3
    )
    k = K_PER_HZ * hz
    # The bilinear reaction has twice the TEM phase. |E|² loses that phase.
    factor = -1j * sin(k * HEIGHT) / ETA
    return (
        factor * integral,
        factor * (intensity(BACK) - intensity(FRONT)),
        k * HEIGHT * integral / (2 * ETA),
    )


def projection(cuts):
    """Fractional RMS error of near-face transverse field averaged in x columns."""
    u, v = FRONT - A, FRONT + A

    def strip(a, b):
        ex = (
            0.5
            * SCALE
            * log(((b * b + u * u) * (a * a + v * v)) / ((b * b + v * v) * (a * a + u * u)))
        )
        ey = SCALE * (atan(b / u) - atan(a / u) - atan(b / v) + atan(a / v))
        return (ex * ex + ey * ey) / (b - a)

    average = fsum(strip(a, b) for a, b in zip(cuts, cuts[1:]))
    return sqrt(max(0, 1 - average / intensity(FRONT)))


def geometry(counts, spacing):
    nx, ny, nz = counts
    cuts = xcuts(nx, spacing)
    dx = [b - a for a, b in zip(cuts, cuts[1:])]
    vertical = end_cuts(HEIGHT, nz, EPS) if spacing == "graded" else (0, HEIGHT / nz)
    dz = [b - a for a, b in zip(vertical, vertical[1:])]
    widths = (dx, [THICKNESS / ny], dz)
    aspect = max(max(d) / min(e) for d in widths for e in widths if d is not e)
    n = 12 * (nx * ny + ny * nz + nz * nx)
    return dict(
        n=n,
        matrix_MiB=16 * n * n / 2**20,
        dx_min=min(dx),
        dx_max=max(dx),
        min_angle_deg=degrees(atan(1 / aspect)),
        projection=projection(cuts),
    )


if __name__ == "__main__":
    for n in (32, 64, 128, 256):
        print(n, reference(FREQ, n))
    print("counts spacing unknowns matrix_MiB min_dx_mm max_dx_mm min_angle_deg rms_percent")
    for counts in (
        (4, 1, 8),
        (6, 1, 12),
        (6, 2, 12),
        (8, 1, 16),
        (8, 2, 16),
        (10, 2, 16),
        (12, 2, 16),
    ):
        for spacing in ("uniform", "center", "graded", "tangent", "edge"):
            x = geometry(counts, spacing)
            print(
                counts,
                spacing,
                x["n"],
                f"{x['matrix_MiB']:.1f}",
                f"{1000 * x['dx_min']:.1f}",
                f"{1000 * x['dx_max']:.1f}",
                f"{x['min_angle_deg']:.2f}",
                f"{100 * x['projection']:.3f}",
            )
