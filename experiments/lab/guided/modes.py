"""Guided mode controls using cylindrical solutions of the full Maxwell equations."""

from dataclasses import dataclass

import numpy as np
from scipy import special as sp
from scipy.optimize import root


@dataclass(frozen=True)
class Pair:
    """Spacing is the unit of length. Both axes lie on the x-axis."""

    materials: tuple[complex, complex]
    frequency: float = 0.15  # k0 D
    core: tuple[float, float] = (0.12, 0.12)
    outside: tuple[float, float] = (0.24, 0.24)


def _k_table(x, count):
    """Return x^n K_n(x) and logarithmic derivatives without large negative powers."""
    values = np.empty(count + 2, complex)
    values[:2] = sp.kv(0, x), x * sp.kv(1, x)
    for i in range(1, count + 1):
        values[i + 1] = 2 * i * values[i] + x * x * values[i - 1]
    return values[:-1], np.arange(count + 1) - values[1:] / values[:-1]


def exterior(w, radii, nmax):
    """Maps outgoing multipoles on two circles to their total exterior traces."""
    n = np.arange(nmax + 1)
    row = n[:, None]
    col = n[None, :]
    small = np.abs(row - col)
    high = row + col
    k, _ = _k_table(w, 2 * nmax)
    tables = [_k_table(w * r, nmax) for r in radii]
    identity = np.eye(len(n))
    even, odd, d_even, d_odd = ([] for _ in range(4))
    for i, b in enumerate(radii):
        j = 1 - i
        own_derivative = np.diag(tables[i][1])
        other = tables[j][0]
        # I_l(w b_i) = ((w b_i)/2)^l / l! times the hypergeometric part.
        y = (w * b / 2) ** 2
        base = sp.hyp0f1(n + 1, y)
        d_incident = n + 2 * y / (n + 1) * sp.hyp0f1(n + 2, y) / base
        # Graf translation. Left target is at angle pi from the other axis.
        factor = ((b / 2) ** n * base / sp.factorial(n))[:, None] * (radii[j] ** n / other)
        factor *= (-1.0) ** (col if i == 0 else row)
        difference = k[small] * (w * w) ** np.minimum(row, col)
        cosine = (difference + k[high]) * factor
        cosine[0] *= 0.5
        sine = (difference - k[high]) * factor
        for block, derivative, transfer, keep in (
            (even, d_even, cosine, slice(None)),
            (odd, d_odd, sine, slice(1, None)),
        ):
            entries = [None, None]
            entries[i] = identity[keep, keep]
            entries[j] = transfer[keep, keep]
            block.append(entries)
            entries = [None, None]
            entries[i] = own_derivative[keep, keep]
            entries[j] = (d_incident[:, None] * transfer)[keep, keep]
            derivative.append(entries)
    return tuple(np.block(rows) for rows in (even, d_even, odd, d_odd))


def _coating(w, a, b, n):
    """Interface logarithmic derivatives and m=0 current transfer at the PEC."""

    def radial(z):
        j, y = sp.jv(n, z), sp.yv(n, z)
        return j, y, n * j - z * sp.jv(n + 1, z), n * y - z * sp.yv(n + 1, z)

    j, y, dj, dy = radial(w * a)
    f, g, df, dg = radial(w * b)
    # Dirichlet Ez and Neumann Hz at r=a. Use the Wronskian for a*E'(a).
    den = f * y - g * j
    return (df * y - dg * j) / den, (df * dy - dg * dj) / (f * dy - g * dj), -2 / (np.pi * den[0])


def impedance(pair, p, order):
    """Eliminate angular coefficients, retaining the two Ez monopoles.

    Returns a 2 by 2 Schur complement for tangential matching and
    the two corresponding PEC currents, up to a common factor.
    """
    eps = np.asarray(pair.materials, complex)
    n = np.arange(order + 1)
    outside = 1 - p * p
    inside = eps - p * p
    k = pair.frequency
    z, dz, h, dh = exterior(k * np.sqrt(-outside + 0j), pair.outside, order)
    count = len(z)
    zero = [0, order + 1]
    higher = np.delete(np.arange(count), zero)
    u, v, current = zip(
        *(_coating(k * np.sqrt(inside[i]), pair.core[i], pair.outside[i], n) for i in range(2))
    )
    # E_z*cos(n theta), eta0 H_z*sin(n theta). Angular derivative maps
    # between the two sets. H_z has no constant term in this polarization.
    e = np.repeat(eps, order + 1)
    d = np.repeat(inside, order + 1)
    coupling = p * np.tile(n, 2) * (e - 1)
    a = d[:, None] * dz - (outside * e * np.concatenate(u))[:, None] * z
    b = np.zeros((count, len(h)), complex)
    b[higher] = coupling[higher, None] * h
    c = coupling[higher, None] * z[higher]
    d_h = d[higher, None] * dh - (outside * np.concatenate(v)[higher])[:, None] * h
    full = np.block([[a, b], [c, d_h]])
    other = np.arange(len(full))
    other = np.delete(other, zero)
    change = np.zeros((len(full), 2), complex)
    change[zero] = np.eye(2)
    change[other] = np.linalg.solve(full[np.ix_(other, other)], -full[np.ix_(other, zero)])
    return full[zero] @ change, (eps * np.array(current) / inside)[:, None] * (
        z[zero] @ change[:count]
    )


def branch(pair, guess, order):
    """Locate a propagating, transversely decaying mode near guess."""

    def scalar(x):
        m, _ = impedance(pair, complex(*x), order)
        det = np.linalg.det(m)
        return det.real, det.imag

    sol = root(scalar, (guess.real, guess.imag), tol=1e-11)
    p = complex(*sol.x)
    m, amps = impedance(pair, p, order)
    _, s, v = np.linalg.svd(m)
    cur = amps @ v.conj().T[:, -1]
    ratio = cur[1] / cur[0]
    if not (p.real > 1 and p.imag < 1e-10 and s[-1] / s[0] < 1e-9):
        raise ValueError((pair, p, ratio, s, sol.message))
    return p, ratio, s[-1] / s[0]
