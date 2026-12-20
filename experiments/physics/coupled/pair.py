"""Open PEC tubes, expressed in global axial and circumferential modes.

This research model assumes equal parallel cylinders and centered, azimuthally
uniform impressed drives. See README.md for units and the spectral weak form.
"""

from dataclasses import dataclass

import numpy as np
from scipy import linalg, sparse, special

from ...galerkin import reference

ETA = reference.ETA


@dataclass(frozen=True)
class Pair:
    """Dimensions in metres except for the spacing in diameters."""

    spacing: float = 1.1
    length: float = 1.0
    radius: float = 0.001
    hz: float = 299.8e6

    @property
    def kappa(self):
        return 6.283185308 * (self.length / 2) * self.hz / 299.8e6

    @property
    def rho(self):
        return 2 * self.radius / self.length


@dataclass(frozen=True)
class Rule:
    branch: int = 32
    panel: int = 16
    split: int = 4
    smooth: int = 96
    rotated: int = 24


def angular(beta, spacing, m, p, *, derivative=False):
    """Upper triangles of scalar and hoop kernels after axial transformation.

    The second azimuthal frame is rotated by pi. Both origins face the gap.
    Orders m <= p are one-dimensional arrays. The beta axis comes first.
    The hoop result is used only at m >= 1. For the spacing derivative the
    self term vanishes and K is differentiated at fixed frequency and radius.
    """
    z = beta[:, None]
    highest = int(p.max())
    iv = special.ive(np.arange(highest + 2), z)
    h = 2 * spacing * z
    kv = special.kve(np.arange(2 * highest + 2), h)
    if derivative:
        kv = -z * (kv[:, 1:] + kv[:, np.abs(np.arange(2 * highest + 1) - 1)])
    far = kv[:, p + m]
    near = kv[:, p - m]
    scale = np.exp(2 * z.real - h) / (4 * np.pi)
    cross = iv[:, m] * iv[:, p] * (far + near) * scale
    mi, pi = np.abs(m - 1), np.abs(p - 1)
    transverse = (
        (iv[:, m + 1] * iv[:, pi] + iv[:, mi] * iv[:, p + 1]) * far
        - (iv[:, m + 1] * iv[:, p + 1] + iv[:, mi] * iv[:, pi]) * near
    ) * (scale / 2)
    if derivative:
        return 0.0, 0.0, cross, transverse
    local = special.kve(np.arange(highest + 2), z) * iv * np.exp(z.real - z) / (4 * np.pi)
    own = local[:, p] * ((p == m) * (1 + (p == 0)))
    hoop = (local[:, pi] + local[:, p + 1]) * (0.5 * (p == m))
    return own, hoop, cross, transverse


def _integrand(case, q, m, p, sign, derivative):
    beta = case.rho * np.emath.sqrt((q - case.kappa) * (q + case.kappa))
    own, hoop, cross, transverse = angular(beta, case.spacing, m, p, derivative=derivative)
    scalar = own + sign * cross
    loop = hoop + sign * transverse
    scale = (case.kappa * case.rho) ** 2 / np.maximum(1, m * p)
    return np.concatenate(((case.kappa / q[:, None]) ** 2 * scalar, -scalar, loop * scale), axis=1)


def _real_nodes(kappa, split, rule):
    """Separate the branch point from the smooth finite real interval."""
    node, weight = special.roots_legendre(rule.branch)
    u = (1 + node) / 2
    w = 1.5 * weight * u**2
    width = min(kappa, 6)
    yield kappa - width * u[::-1] ** 3, width * w[::-1]
    yield kappa + 6 * u**3, 6 * w
    node, weight = special.roots_legendre(rule.panel)
    for start, stop in ((0, kappa - width), (kappa + 6, split)):
        if stop > start:
            count = int(np.ceil((stop - start) / 8))
            half = (stop - start) / (2 * count)
            mid = start + half * (1 + 2 * np.arange(count))
            yield (mid[:, None] + half * node).ravel(), np.tile(half * weight, count)


@dataclass
class Moments:
    case: Pair
    sign: int
    axial: int
    angular: int
    values: np.ndarray
    lift: np.ndarray | None = None

    def matrix(self, axial=None, angular=None):
        """Assemble unknowns in order I_0, ..., I_M, D_1, ..., D_M."""
        n = self.axial if axial is None else axial
        limit = self.angular if angular is None else angular
        if n > self.axial or limit > self.angular:
            raise ValueError("Insufficient moments")
        rows, cols = np.triu_indices(n)
        lookup = np.empty((n, n), int)
        ids = rows * self.axial - rows * (rows - 1) // 2 + cols - rows
        lookup[rows, cols] = lookup[cols, rows] = ids
        groups = 1 + 2 * limit
        out = np.zeros((groups, n, groups, n), complex)
        for index, (m, p) in enumerate(zip(*np.triu_indices(self.angular + 1))):
            if p > limit:
                continue
            axial_term, charge, loop = self.values[:, index][:, lookup]
            dm, dp = limit + m if m else 0, limit + p if p else 0
            out[m, :, p] += axial_term
            out[dm, :, dp] += charge
            if m > 0:
                out[m, :, p] += loop
                out[dm, :, dp] += loop
                out[dm, :, p] -= loop
                out[m, :, dp] -= loop
            if p != m:
                for i in (m, dm):
                    for j in (p, dp):
                        out[j, :, i] = out[i, :, j]
        return out.reshape((groups * n, groups * n))


def moments(
    case, axial, angular, sign=-1, *, derivative=False, rule=Rule(), tail=None, common=False
):
    """Integrate at fixed symmetry. sign=-1 drives opposite voltages.

    A tail here projects the angular kernels before axial integration. Use
    the solve-time projection instead to compare many spaces on one matrix.
    """
    if case.spacing <= 1 or sign not in (-1, 1) or not 0 <= angular <= 16:
        raise ValueError("Require disjoint tubes, a symmetry sign and 0 to 16 angular modes")
    if common and tail is None:
        raise ValueError("Specify the first tail order when adding the common shape")
    m, p = np.triu_indices(angular + 1)
    rows, cols = np.triu_indices(axial)
    split = max(rule.split * axial + 8, case.kappa + 8)
    output = angular if tail is None else tail + int(common)
    total = np.zeros((3 * (output + 1) * (output + 2) // 2, len(rows)), complex)
    lift = None
    if tail is not None:
        lift, d_lift = _maps(angular, tail, case.spacing, common)
        i, j = np.triu_indices(output + 1)

        def upper(left, right):
            a, b = m[:, None], p[:, None]
            return left[a, i] * right[b, j] + (a != b) * left[b, i] * right[a, j]

        project = upper(lift, lift)
        if derivative:
            moving = upper(d_lift, lift) + upper(lift, d_lift)

    def factors(q, w):
        # Project the upper triangle of each of the three symmetric forms.
        # The loop factor already contains the angular primitive 1/(m p).
        def raw(dx):
            return _integrand(case, q, m, p, sign, dx).reshape(-1, len(m))

        a = raw(derivative)
        if tail is not None:
            a = a @ project
            if derivative:
                a += raw(False) @ moving
        return (a.reshape(len(q), -1) * w[:, None]).T

    for q, w in _real_nodes(case.kappa, split, rule):
        block = max(8, 1_500_000 // len(rows))
        for start in range(0, len(q), block):
            sl = slice(start, start + block)
            j = reference.odd_bessels(axial, q[sl])
            total += factors(q[sl], w[sl]) @ (j[rows] * j[cols]).T

    # Beyond the largest turning point J_n J_l splits into a smooth term
    # and an oscillatory term whose integration path can be rotated.
    n = reference.orders(axial)[:, None]
    nodes, weights = special.roots_legendre(rule.smooth)
    u = (1 + nodes) / 2
    q = split / u
    h = special.hankel1e(n, q)
    transform = factors(q, weights * split / (4 * u**2))
    for start in range(0, len(rows), 12000):
        sl = slice(start, start + 12000)
        i, j = rows[sl], cols[sl]
        smooth = h.real[i] * h.real[j] + h.imag[i] * h.imag[j]
        total[:, sl] += transform @ smooth.T

    t, weights = special.roots_laguerre(rule.rotated)
    q = split + 0.5j * t
    h = special.hankel1e(n, q)
    oscillatory = factors(q, weights * 0.25j * np.exp(2j * split)) @ (h[rows] * h[cols]).T
    total += oscillatory.real
    total *= 1j * ETA * np.pi / case.kappa
    if not np.isfinite(total).all():
        raise ArithmeticError("Nonfinite spectral moment. Check mode orders and geometry.")
    return Moments(case, sign, axial, output, total.reshape(3, -1, len(rows)), lift)


def common_shape(angular, spacing):
    """Cosine moments and their derivatives for two equal line charges."""
    m = np.arange(1, angular + 1)
    h = 0.5 / spacing
    n = m[:, None] + m
    k = special.binom(n, m) * h**n / n
    a = np.diag(1 / m) + k
    source = -(h**m) / m
    coeff = linalg.solve(a, source, assume_a="pos")
    rhs = (-m * source + (n * k) @ coeff) / spacing
    return coeff, linalg.solve(a, rhs, assume_a="pos")


def _maps(angular, first, spacing, common=False):
    """Keep free m < first, then a geometric tail starting at m = first."""
    if not 1 <= first <= angular:
        raise ValueError("The tail must start at a retained positive order")
    t = np.eye(angular + 1, first + 1)
    index = np.arange(angular + 1 - first)
    t[first:, first] = np.exp(-np.arccosh(spacing) * index)
    dt = np.zeros_like(t)
    dt[first:, first] = -index * t[first:, first] / np.sqrt(spacing**2 - 1)

    if common:
        if first == angular:
            raise ValueError("Need a second harmonic for two tails")
        raw, slope = common_shape(angular, spacing)
        # Remove the component of the common column along the differential
        # column and normalize. Differentiate both operations explicitly.
        b = t[first:, first]
        db = dt[first:, first]
        v, dv = raw[first - 1 :], slope[first - 1 :]
        ratio = (b @ v) / (b @ b)
        dratio = (db @ v + b @ dv - 2 * ratio * (b @ db)) / (b @ b)
        u, du = v - ratio * b, dv - dratio * b - ratio * db
        norm = linalg.norm(u)
        reduced = u / norm
        derivative = (du - reduced * (reduced @ du)) / norm
        t = np.column_stack((t, np.pad(reduced, (first, 0))))
        dt = np.column_stack((dt, np.pad(derivative, (first, 0))))
    return t, dt


def reduction(axial, angular, first, spacing, common=False):
    t, dt = _maps(angular, first, spacing, common)

    def expand(a):
        both = linalg.block_diag(a, a[1:, 1:])
        return sparse.kron(both, sparse.eye(axial), format="csr")

    return expand(t), expand(dt)


@dataclass
class Solution:
    """Cosine coefficients of axial current and the divergence primitive.

    The primitive divided by j omega gives charge between a cut and the
    positive rim. y is modal admittance. derivative is dy/dx.
    """

    case: Pair
    sign: int
    axial: np.ndarray
    primitive: np.ndarray
    y: complex
    derivative: complex
    basis_term: complex


def solve(terms, drive, *, axial=None, angular=None, tail=None, common=False, derivative=None):
    """For each drive width in metres, return the current per unit voltage."""
    if terms.lift is not None and tail is not None:
        raise ValueError("Already compressed the angular kernels")
    if common and tail is None:
        raise ValueError("Specify the first tail order when adding the common shape")
    if not all(0 < w <= terms.case.length for w in drive):
        raise ValueError("The drive must fit on the tube")
    n = terms.axial if axial is None else axial
    limit = terms.angular if angular is None else angular
    a = terms.matrix(n, limit)
    b = np.zeros((len(a), len(drive)))
    for index, width in enumerate(drive):
        b[:n, index] = reference.excitation(
            n, fraction=width / terms.case.length
        ) / reference.orders(n)
    if tail is None:
        reduced, source = a, b
    else:
        u, du = reduction(n, limit, tail, terms.case.spacing, common)
        reduced, source = (u.T @ a) @ u, u.T @ b
    scale = 1 / np.sqrt(abs(reduced).max(axis=1))
    scaled = scale[:, None] * reduced * scale
    coeff = scale[:, None] * linalg.solve(scaled, scale[:, None] * source, assume_a="sym")
    current = coeff if tail is None else u @ coeff
    basis_term = np.zeros(len(drive), complex)
    slope = np.full(len(drive), np.nan + 1j * np.nan)
    if derivative is not None:
        if tail is not None:
            basis_term = 2 * np.sum((du @ coeff) * (b - a @ current), axis=0)
        slope = basis_term - np.sum(current * (derivative.matrix(n, limit) @ current), axis=0)
    results = []
    for index, c in enumerate(current.T):
        coeffs = c.reshape(-1, n) / reference.orders(n)
        d = np.vstack((coeffs[0], coeffs[limit + 1 :]))
        z = coeffs[: limit + 1]
        if terms.lift is not None:
            z = terms.lift[:, : limit + 1] @ z
            d = terms.lift[:, : limit + 1] @ d
            basis_term[index] = np.nan
        results.append(
            Solution(terms.case, terms.sign, z, d, b[:, index] @ c, slope[index], basis_term[index])
        )
    return results


def radiation(solution, order=28):
    """Independently integrate the spatial far field over both current sheets.

    Integrate z=L sin(theta) by midpoint in theta. The Jacobian cancels
    the rim factor in circumferential current. No spectral kernel is used.
    """
    case = solution.case
    nm, n = solution.axial.shape
    m = np.arange(nm)
    points = 2 * n + 2 * int(case.kappa) + 32
    theta = ((np.arange(points) + 0.5) / points - 0.5) * np.pi
    phase = reference.orders(n)[:, None] * theta
    z = (solution.axial @ np.cos(phase)) * np.cos(theta)
    w = ((solution.axial - solution.primitive) * reference.orders(n)) @ np.sin(phase)
    w *= case.rho / np.maximum(1, m[:, None])
    u, weights = special.roots_legendre(order)
    axial_phase = np.exp(1j * case.kappa * np.outer(u, np.sin(theta))) * (np.pi / points)
    phi = np.arange(2 * nm + 24) * (np.pi / (nm + 12))
    z_ring = axial_phase @ z.T @ np.cos(np.outer(m, phi))
    w_ring = axial_phase @ w.T @ np.sin(np.outer(m, phi))
    psi = np.arange(order) * (2 * np.pi / order)
    rx = np.outer(np.sqrt(1 - u**2), np.cos(psi))
    ry = np.outer(np.sqrt(1 - u**2), np.sin(psi))
    field = np.zeros((3, order, order), complex)
    for frame, amplitude in ((1, 1), (-1, solution.sign)):
        angle = rx[..., None] * (np.cos(phi) - case.spacing) + ry[..., None] * np.sin(phi)
        factor = amplitude * np.exp(1j * case.kappa * case.rho * frame * angle)
        tangential = factor * w_ring[:, None] * frame
        field[0] -= np.mean(tangential * np.sin(phi), axis=-1)
        field[1] += np.mean(tangential * np.cos(phi), axis=-1)
        field[2] += np.mean(factor * z_ring[:, None], axis=-1)
    radial = field[0] * rx + field[1] * ry + field[2] * u[:, None]
    square = (abs(field) ** 2).sum(axis=0) - abs(radial) ** 2
    return ETA * case.kappa**2 / (16 * np.pi) * (weights @ square.mean(axis=1))
