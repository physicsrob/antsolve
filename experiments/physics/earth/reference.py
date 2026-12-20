"""Separate Sommerfeld integration with outgoing and incoming Hankel contours.

A downward bend in μ avoids the lossless soil branch. Split J at a real
horizontal wavenumber beyond the branch. Continue each Hankel function in
its decaying sector. The reference needs no large-u asymptotic subtraction.
"""

import numpy as np
from scipy import special as sp


def contour(a, b, eps, *, order=28, image_removed=True):
    """Value and derivatives, normalized like kernel.residual. Inputs are scalars."""
    if a + b <= 0 or min(a, b) < 0 or eps.real < 1 or eps.imag > 0:
        raise ValueError("unsupported material or separation")
    if eps == 1:
        return np.zeros((3, 4), complex)
    t, w = sp.roots_legendre(order)
    gamma = (eps - 1) / (eps + 1) if image_removed else 0
    stop = np.sqrt(max(eps.real, 1)) + 1
    xe = np.sqrt(stop**2 - 1)
    lim = max(0.25, (order / 6) / (1 + b))
    rise = min(0.5, 3 / (1 + b))

    def nodes(cuts):
        panels = []
        for lo, hi in zip(cuts, cuts[1:]):
            n = max(1, int(np.ceil((hi - lo) / lim)))
            panels.extend(np.linspace(lo, hi, n + 1)[:-1])
        edges = np.array(panels + [cuts[-1]])
        width = np.diff(edges)[:, None] / 2
        return (edges[:-1, None] + (1 + t) * width).ravel(), (w * width).ravel()

    def integrate(mu, u, soil, weight, wave=sp.jv):
        rs = (mu - soil) / (mu + soil) + gamma
        if image_removed:
            # Rationalizing avoids catastrophic subtraction in this control, too.
            rp = (2 * (1 - eps) / (eps + 1)) / ((mu + soil) * (mu + soil / eps))
        else:
            rp = (eps * mu - soil) / (eps * mu + soil)
        j0, j1, j2, j3 = [wave(m, b * u) for m in range(4)]

        def dyad(f0, f1, f2):
            cc, ss = (f0 - f2) / 2, (f0 + f2) / 2
            return np.column_stack(
                [
                    rs * ss - rp * mu**2 * cc,
                    rs * cc - rp * mu**2 * ss,
                    rp * u**2 * f0,
                    1j * rp * mu * u * f1,
                ]
            )

        matrix = dyad(j0, j1, j2)
        radial = dyad(-j1, (j0 - j2) / 2, (j1 - j3) / 2)
        v = weight * np.exp(-1j * mu * a)
        return np.stack([v @ matrix, (-1j * v * mu) @ matrix, (v * u) @ radial])

    # Propagating part. Grade the endpoint μ=0 for high conductivity.
    y, z = nodes([0, 0.03, 0.12, 0.5, 1.0])
    soil = np.sqrt(eps - 1 + y**2)
    total = integrate(y, np.sqrt(1 - y**2), soil, z)
    # The x coordinate in μ=-i x is deflected above the branch, giving
    # Im(ε-1-x²) < 0 even for lossless soil. Match back onto the real axis.
    y, z = nodes([0, 0.03, 0.12, 0.5, xe])
    phase = np.pi * y / xe
    x = y + 1j * rise * np.sin(phase)
    total += integrate(
        -1j * x,
        np.sqrt(1 + x**2),
        np.sqrt(eps - 1 - x**2),
        1j * z * (1 + 1j * rise * np.pi / xe * np.cos(phase)),
    )

    # Geometrically expanding tail panels. Re u - |Im u| > sqrt(Re ε)
    # keeps both rays on a single sheet of sqrt(u²-ε).
    end = (58 if image_removed else 68) / (a + b if b >= a else a)
    n = max(1, int(np.ceil(np.log2(1 + end / stop))))
    edges = stop * (2.0 ** np.linspace(0, np.log2(1 + end / stop), n + 1) - 1)
    width = np.diff(edges)[:, None] / 2
    y, z = (edges[:-1, None] + (1 + t) * width).ravel(), (w * width).ravel()
    waves = [(1 + 1j, sp.hankel1), (1 - 1j, sp.hankel2)] if b >= a else [(1, sp.jv)]
    for direction, wave in waves:
        u = stop + direction * y
        x = np.sqrt(u**2 - 1)
        total += integrate(
            -1j * x, u, -1j * np.sqrt(u**2 - eps), 1j * z * direction * u / x / len(waves), wave
        )
    return total


def interface_trace(b, eps):
    """Exact rr + φφ + zz/ε for the total field at distinct interface points.

    With μ²=1-u² and v²=ε-u², the direct plus reflected combination
    becomes 4/(μ+v) after changing to the u du measure. Apply the scalar
    Weyl identity to (v-μ)/(ε-1) and take two height derivatives.
    """
    if b <= 0:
        raise ValueError("need distinct interface points")
    if eps == 1:
        return 2j * np.exp(-1j * b) / b

    def wave(r):
        return (1 + 1j * r) * np.exp(-1j * r)

    return 4j * (wave(np.sqrt(eps) * b) - wave(b)) / ((eps - 1) * b**3)
