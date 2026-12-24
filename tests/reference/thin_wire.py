"""Fixed PEC rings and direct filament-field checks for the five free-space controls."""

from functools import cache

import numpy as np

from antsolve.kernels import NEC2


@cache
def nodes(order):
    return np.polynomial.legendre.leggauss(order)


def dyadic(g, abc, points, order, *, centers=False):
    """E per axial source filament, via NEC-2 Part I, equations 1 and 6.

    Points and geometry are in wavelengths. The center check includes the
    observer radius in the scalar distance, as the historical matrix does.
    Physical ring locations have their own geometric offset and need none.
    Restricted to the ordinary free-space filament inside the KH cutoff.
    """
    length, direction = g.length.numpy(), g.direction.numpy()
    displacement = points[:, None, :] - g.center.numpy()
    z = np.sum(displacement * direction, axis=-1)
    perp = displacement - z[..., None] * direction
    offset = g.radius.numpy()[:, None] if centers else 0.0
    rho = np.sqrt(np.sum(perp**2, axis=-1) + offset**2)
    if np.any(rho == 0) or np.any(z**2 + rho**2 >= 1):
        raise ValueError("Requires nonzero radial distance and all centers inside one wavelength")

    # s = z + rho sinh(u) gives R = rho cosh(u), ds = R du.
    lo = np.arcsinh((-length / 2 - z) / rho)
    hi = np.arcsinh((length / 2 - z) / rho)
    panels = np.ceil((hi - lo) / 1.5).astype(int)
    step = (hi - lo) / panels
    a, b, c = (v.numpy() for v in abc)
    k = NEC2.two_pi
    x, w = nodes(order)
    contributions = np.zeros_like(displacement, dtype=complex)
    for panel in range(panels.max()):
        rows, cols = np.nonzero(panels > panel)
        for start in range(0, len(rows), 8192):
            i = rows[start : start + 8192]
            j = cols[start : start + 8192]
            du = step[i, j, None] / 2
            u = lo[i, j, None] + du * (2 * panel + 1 + x)
            r = rho[i, j, None] * np.cosh(u)
            ks = k * (z[i, j, None] + rho[i, j, None] * np.sinh(u))
            current = (
                (a[j] + c[j])[:, None]
                + b[j, None] * np.sin(ks)
                - 2 * c[j, None] * np.sin(ks / 2) ** 2
            )
            q = k * r
            weight = du * w * current * np.exp(-1j * q) / r**2
            # Expand (k^2 I + Hessian) exp(-jkR)/R against the source tangent.
            alpha = q**2 - 1 - 1j * q
            beta = 3 + 3j * q - q**2
            t = np.tanh(u)
            axial = np.sum(weight * (alpha + beta * t**2), axis=-1)
            radial = np.sum(-weight * beta * t / np.cosh(u), axis=-1)
            contributions[i, j] += (
                axial[:, None] * direction[j] + radial[:, None] * perp[i, j] / rho[i, j, None]
            )
    return -1j * NEC2.field_scale * contributions / g.wavelength.item()
