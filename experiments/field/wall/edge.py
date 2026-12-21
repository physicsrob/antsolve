"""A local electrostatic wedge calculation for choosing z cuts to test."""

from cmath import acos, cos, sin
from math import copysign, pi


def exponent(epsilon):
    """Leading finite-energy contrast mode at a 90 degree dielectric edge."""
    return 2 * acos((epsilon - 1) / (2 * (epsilon + 1))) / pi


def end_cuts(length, count, epsilon):
    """Symmetric cuts, graded mildly towards each end of a physical interval."""
    p = 1 / exponent(epsilon).real

    def f(t):
        return copysign(0.5 * length * (1 - (1 - abs(t)) ** p), t)

    return [f((2 * i - count) / count) for i in range(count + 1)]


def verify():
    # A full path around the edge must return both potential and normal
    # displacement to their initial values. The transfer determinant is one.
    for eps in (1, 2, 4 - 0.2j, 10):
        a = pi * exponent(eps) / 2
        trace = 2 * cos(a) * cos(3 * a) - (eps + 1 / eps) * sin(a) * sin(3 * a)
        assert abs(trace - 2) < 1e-13
        assert 2 / 3 < exponent(eps).real <= 1
    assert exponent(1) == 1


if __name__ == "__main__":
    verify()
    eps = 4 - 0.2j
    print("Exponent", exponent(eps))
    for nz in (8, 12, 16, 20, 24):
        cuts = end_cuts(2.4, nz, eps)
        widths = [b - a for a, b in zip(cuts, cuts[1:])]
        print(nz, min(widths), max(widths))
