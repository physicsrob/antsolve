"""Weak mixed-potential form on straight, piecewise linear current paths."""

from dataclasses import dataclass
from functools import lru_cache

import numpy as np
from scipy import interpolate, sparse, special

from experiments.physics.earth.kernel import residual
from experiments.physics.earth.wire import rays

ETA = 376.73
K = 6.283185308 * 7.2 / 299.8


@lru_cache(maxsize=4)
def reflected(soil, fine=False):
    """Image-subtracted Sommerfeld dyad on log range and polar angle."""
    radii = np.geomspace(1e-4, 4.6, 205 if fine else 115)
    angle = np.linspace(0, np.pi / 2, 29 if fine else 17)
    tables = []
    for group in np.array_split(radii, 18):
        a = group[:, None] * np.cos(angle)
        b = group[:, None] * np.sin(angle)
        end = max(38.0, (270 if fine else 155) / group.min())
        value = residual(a, b, soil, cutoff=end, order=18 if fine else 14, taper=14)
        tables.append(group[:, None, None] * value[:, :, 0, :])
    scaled = np.concatenate(tables)

    def component(j):
        real, imag = [
            interpolate.RectBivariateSpline(np.log(radii), angle, data[..., j], kx=5, ky=5)
            for data in (scaled.real, scaled.imag)
        ]

        def at(z_sum, rho):
            r = K * np.hypot(z_sum, rho)
            if np.min(r) < radii[0] or np.max(r) > radii[-1]:
                raise ValueError("separation outside reflected table")
            xy = np.log(r), np.arctan2(rho, z_sum)
            return (real.ev(*xy) + 1j * imag.ev(*xy)) / r

        return at

    return tuple(component(j) for j in range(4))


def _static(x, separation, *, ring, order):
    """Second to fourth primitives of 1/R, optionally averaged over equal rings."""
    values, index = np.unique(abs(x), return_inverse=True)
    index = index.reshape(x.shape)
    sign = np.sign(x)
    a = separation
    if ring:
        q, w = special.roots_legendre(order)
        d, w = 2 * a * np.sin(np.pi * (1 + q) / 4), w / 2
    else:
        d, w = np.array([a]), np.ones(1)
    u = values[:, None]
    r = np.hypot(u, d)
    # Remove the log angular singularity analytically. For rings
    # mean(log d)=log a and mean(d^2 log(d/a))=a^2.
    v = np.log((u + r) / a)
    first = (u * v - r) @ w
    second = ((u**2 / 2 - d**2 / 4) * v - 3 * u * r / 4) @ w
    third = ((u**3 / 6 - d**2 * u / 4) * v + r * (5 * d**2 / 12 - 11 * r**2 / 36)) @ w
    if ring:
        second += a**2 / 4
        third += a**2 * values / 4
    return first[index], sign * second[index], third[index]


def _smooth(x, grid, values):
    """Analogous primitives of a smooth even kernel."""
    spline = interpolate.CubicSpline(grid, values)
    return tuple(
        spline.antiderivative(j)(abs(x)) * (np.sign(x) if j == 3 else 1) for j in (2, 3, 4)
    )


def _charge(primitive, image_sum):
    return (1 if image_sum else -1) * np.diff(np.diff(primitive, axis=0), axis=1)


@dataclass
class Path:
    edges: np.ndarray
    order: int

    def __post_init__(self):
        h = np.diff(self.edges)
        n = len(h)
        self.slope = sparse.diags([-1 / h, 1 / h], [0, 1], shape=(n, n + 1), format="csr")
        self.jump = -self.slope.T @ sparse.diags(h) @ self.slope
        self.trace = sparse.diags([1] + [0] * (n - 1) + [-1])
        x, w = special.roots_legendre(self.order)
        x = (1 + x) / 2
        self.samples = (self.edges[:-1, None] + h[:, None] * x).ravel()
        weight = h[:, None] * (w / 2)
        row = np.arange(len(self.samples))
        col = np.repeat(np.arange(n), self.order)
        self.current = sparse.csr_matrix(
            (
                np.r_[(weight * (1 - x)).ravel(), (weight * x).ravel()],
                (np.r_[row, row], np.r_[col, col + 1]),
            ),
            shape=(len(row), n + 1),
        )
        self.charge = sparse.csr_matrix((weight.ravel(), (row, col)), shape=(len(row), n))

    def current_integral(self, primitives, image_sum):
        # I'' extended by zero is a jump in slope plus delta-prime end traces.
        a, b, c = primitives
        j, t = self.jump, self.trace
        q = 1 if image_sum else -1
        return j @ (c @ j - q * (b @ t)) - t @ (b @ j - q * (a @ t))

    def own(self, radius, height, soil, *, vertical, fine=False):
        """Diagonal branch blocks with static self rings and exact axial PEC image."""
        gamma = (soil - 1) / (soil + 1)
        s = self.edges
        x = s[:, None] - s
        g = np.r_[0, np.geomspace(1e-5, 2.05 * s[-1], 1300 if fine else 640)]
        q = 44 if fine else 24
        direct = _static(x, radius, ring=True, order=q)
        dynamic = np.empty(len(g), complex)
        dynamic[0] = -1j * K
        dynamic[1:] = np.expm1(-1j * K * g[1:]) / g[1:]
        dynamic = _smooth(x, g, dynamic)
        direct = tuple(a + b for a, b in zip(direct, dynamic))
        vector = self.current_integral(direct, False)
        scalar = _charge(direct[0], False)
        # The radiation kernel is smooth even on a coincident pair.
        # Use direct Gauss projection to avoid cancellation of four
        # antiderivative traces for short cells far apart.
        imag = -K * np.sinc(K / np.pi * (self.samples[:, None] - self.samples))
        vector.imag, scalar.imag = self.mutual(self, imag, imag)
        if soil == 1:
            return vector, scalar

        if vertical:
            return self._vertical(vector, scalar, height, radius, soil, q, fine)
        rr = reflected(soil, fine)[0]
        r = np.hypot(2 * height, g)
        image = _static(x, 2 * height, ring=False, order=q)
        field = K**2 * rr(2 * height, g) - 1j * K * gamma * np.exp(-1j * K * r) / r
        # The charge mirror reverses for either orientation. Use the
        # line-wave dynamic part and replace only its static potential.
        smooth = _smooth(x, g, np.expm1(-1j * K * r) / r)
        scalar -= gamma * _charge(image[0] + smooth[0], False)
        vector += self.current_integral(_smooth(x, g, field), False) / (1j * K)
        return vector, scalar

    def _vertical(self, vector, scalar, height, radius, soil, q, fine):
        """Use exact Laplace moments for the image-subtracted vertical dyad."""
        gamma = (soil - 1) / (soil + 1)
        s = self.edges
        distance = 2 * height + s[:, None] + s
        charge = _static(distance, radius, ring=True, order=q)
        primitive = tuple(
            distance**j / factorial * (np.log(distance) - harmonic)
            for j, factorial, harmonic in ((1, 1, 1), (2, 2, 1.5), (3, 6, 11 / 6))
        )
        r = 2 * height + self.samples[:, None] + self.samples
        dyn = np.expm1(-1j * K * r) / r
        dv, ds = self.mutual(self, dyn, dyn)
        vector += gamma * (self.current_integral(primitive, True) + dv)
        scalar -= gamma * (_charge(charge[0], True) + ds)

        mu, u, w, _, _ = rays(22 if fine else 16, soil, 22 / (K * height))
        root = np.sqrt(soil - 1 + mu**2)
        rp_delta = 2 * (1 - soil) / ((soil + 1) * (mu + root) * (mu + root / soil))
        weight = w * u**2 * rp_delta * np.exp(-2j * K * height * mu)
        v = -1j * K * mu[:, None] * np.diff(s)
        phase = np.exp(-1j * K * mu[:, None] * s[:-1]) * np.diff(s)
        mean = np.expm1(v) / v
        first = np.where(abs(v) < 1e-4, 0.5 + v / 6 + v**2 / 24, (mean - 1) / v)
        moment = np.zeros((len(mu), len(s)), complex)
        moment[:, :-1] += first * phase
        moment[:, 1:] += (mean - first) * phase
        vector -= 1j * K * (moment.T @ (weight[:, None] * moment))
        return vector, scalar

    def mutual(self, other, vector, scalar):
        v = self.current.T @ vector @ other.current
        s = self.charge.T @ scalar @ other.charge
        return v, s


def horizontal(path, height, soil, *, fine=False):
    """Precompute range splines shared by all distinct angles in the radial fan."""
    gamma = (soil - 1) / (soil + 1)
    g = np.r_[0, np.geomspace(1e-6, 2.05 * path.edges[-1], 1500 if fine else 670)]
    rr, pp, _, _ = reflected(soil, fine)
    r = np.hypot(2 * height, g)
    mirror = gamma * np.exp(-1j * K * r) / r
    transverse = pp(2 * height, g)
    spline = interpolate.CubicSpline(
        g,
        np.column_stack(
            (-mirror, -1j * K * transverse, -1j * K * (rr(2 * height, g) - transverse))
        ),
    )
    a, b = path.samples[:, None], path.samples

    def pair(cosine):
        rho = np.sqrt((a - b) ** 2 + 2 * (1 - cosine) * a * b)
        radial = (a - b * cosine) * (cosine * a - b) / rho**2
        image, phi, change = np.moveaxis(spline(rho), -1, 0)
        scalar = np.exp(-1j * K * rho) / rho + image
        vector = cosine * (scalar + phi) + radial * change
        return path.mutual(path, vector, scalar)

    return pair


def crossing(vertical, radial, height, soil, radius, *, fine=False):
    """Vertical ring to radial line for static charge. Dynamic fields use the axes."""
    gamma = (soil - 1) / (soil + 1)
    z, r = vertical.samples[:, None], radial.samples
    distance = np.hypot(z, r)
    image = np.hypot(z + 2 * height, r)
    # The ideal spoke carries constant current. Omit its zero charge
    # before averaging, since it would intersect the vertical ring.
    active = slice(radial.order, None)

    def mean(offset):
        d = np.hypot(offset, r[active] + radius)
        m = 4 * radius * r[active] / d**2
        return 2 / np.pi * special.ellipk(m) / d

    scalar = np.expm1(-1j * K * distance) / distance - gamma * np.expm1(-1j * K * image) / image
    scalar[:, active] += mean(z) - gamma * mean(z + 2 * height)
    scalar[:, : radial.order] = 0
    rz = reflected(soil, fine)[3]
    vector = -1j * K * rz(z + 2 * height, r)
    return vertical.mutual(radial, vector, scalar)
