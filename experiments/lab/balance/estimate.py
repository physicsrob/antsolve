"""Reproduce the dipole shift with one trial current. Standard library only."""

from math import cos, factorial, fsum, log, pi, sin, isclose

LENGTH = 0.2032
A = 0.315e-3
B = 1.85e-3
EPSILON = 2.3
DRIVE = 2e-3
C = 299.8e6
ETA = 376.73
NORMALIZING = sin(pi * DRIVE / (2 * LENGTH)) / (pi * DRIVE / (2 * LENGTH))


def loading(*, air_gap=0.0, tip=0.0, feed=0.0, er=EPSILON):
    """Long-wavelength radial screening, weighted by the squared charge."""
    if not (
        0 <= air_gap <= B - A and 0 <= tip and 0 <= feed and tip + feed <= LENGTH / 2 and er >= 1
    ):
        raise ValueError("invalid annulus or axial extent")

    def fraction(x):
        return 2 * x / LENGTH - sin(2 * pi * x / LENGTH) / pi

    return (1 - 1 / er) * log(B / (A + air_gap)) * (fraction(LENGTH / 2 - tip) - fraction(feed))


def _integrals(x):
    """Si(x), Ci(x)-log(x)-EulerGamma, from their entire power series."""
    terms = [(1j * x) ** n / (n * factorial(n)) for n in range(1, 49)]
    return fsum(z.imag for z in terms), fsum(z.real for z in terms)


def terms(x, tau):
    """Ohmic contributions at x=L/wavelength, from one cosine trial function."""
    if not 0.3 <= x <= 0.6:
        raise ValueError("this estimate covers only the first resonance")
    k = 2 * pi * x
    first, second = k - pi * pi / k, k / pi + pi / k

    def f(z):
        si, ci = _integrals(z)
        return si, ci, si - (1 - cos(z)) / z if z else 0.0, ci - (sin(z) / z if z else 1.0)

    sm, cm, tm, um = f(pi - k)
    sp, cp, tp, up = f(pi + k)
    scale = ETA / (4 * pi * NORMALIZING**2)
    radiation = 0.5 * scale * (first * (tp - tm) + second * (cm - cp))
    log_term = scale * first * log(2 * LENGTH / A)
    remainder = 0.5 * scale * (first * (um + up) + second * (sm + sp))
    dielectric = scale * pi * pi / k * tau
    return radiation, log_term, remainder, dielectric


def zero(tau):
    low, high = 0.36, 0.50
    for _ in range(50):
        mid = 0.5 * (low + high)
        if fsum(terms(mid, tau)[1:]) < 0:
            low = mid
        else:
            high = mid
    return mid


def radiation(x):
    """Integrate the thin-line far field directly, in ohms."""
    k = 2 * pi * x
    samples = 4096

    def current(u):
        return cos(0.5 * k * u) * 2 * pi / (pi * pi - (k * u) ** 2)

    return (
        ETA
        * k
        * k
        / (8 * pi * NORMALIZING**2)
        * 2
        / samples
        * fsum((1 - u * u) * current(u) ** 2 for u in ((m + 0.5) / samples for m in range(samples)))
    )


def main():
    for name, args in (
        ("bare", {"er": 1.0}),
        ("flush", {}),
        ("4 mm each tip", {"tip": 0.004}),
        ("8 mm each tip", {"tip": 0.008}),
        ("2 mm across feed", {"feed": 0.001}),
        ("50 um air film", {"air_gap": 0.00005}),
        ("er = 2.0", {"er": 2.0}),
    ):
        tau = loading(**args)
        x = zero(tau)
        r, central, other, plastic = terms(x, tau)
        if not abs(central + other + plastic) < 1e-9 or not isclose(r, radiation(x), rel_tol=1e-7):
            raise ArithmeticError("reaction and radiation checks failed")
        print(
            f"{name:<18} {tau:.6f}  {x * C / LENGTH / 1e6:7.3f} MHz   "
            f"R {r:6.2f} Ω  X {central:+7.2f} {other:+7.2f} {plastic:+7.2f} Ω"
        )


if __name__ == "__main__":
    main()
