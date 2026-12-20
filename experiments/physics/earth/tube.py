"""Work and flux for a prescribed, smooth, azimuthally uniform tube current.

The one axial mode belongs to a single 1, sin, cos−1 interval. It is 1 A
at the center and vanishes at both ends. No contact or surface-current
redistribution is assumed. Distances are in wavelengths.
"""

from dataclasses import dataclass

import numpy as np
from scipy.special import ellipe, ellipk, i0e, j0, roots_legendre

from .kernel import image, residual
from .wire import K, ETA, rays


RADIUS = 0.001
LENGTH = 0.02
HALF = K * LENGTH / 2
NORM = 2 * np.sin(HALF / 2) ** 2
SCALE = ETA * K**2 / (4 * np.pi)


def axial(height, eps, order=16, tail=34):
    """Axial result and leading circumference correction beyond the static image."""
    t, w = roots_legendre(order)
    cuts = np.unique(np.clip([0, 2 * height, 6 * height, LENGTH], 0, LENGTH))
    half = np.diff(cuts)[:, None] / 2
    d = (cuts[:-1, None] + (t + 1) * half).ravel()
    width = (LENGTH - d[:, None]) / 2
    mid = width * t

    def current(x):
        return 1 - 2 * np.sin(K * x / 2) ** 2 / NORM

    corr = (width * current(mid - d[:, None] / 2) * current(mid + d[:, None] / 2)) @ w
    prime = (
        width
        * (K / NORM) ** 2
        * np.sin(K * (mid - d[:, None] / 2))
        * np.sin(K * (mid + d[:, None] / 2))
    ) @ w
    weight = 2 * corr * (half * w).ravel()
    second = RADIUS**2 * prime * (half * w).ravel()
    a, b = 2 * K * height, K * d
    z = residual(a, b, eps, cutoff=tail / a, order=order, scale=min(1, 6 / np.sqrt(abs(eps))))
    gamma = (eps - 1) / (eps + 1)
    pic = gamma * image(a, b)
    z += pic
    r = np.hypot(a, b)
    t = (b / r) ** 2
    static = 1j * gamma * np.column_stack([(1 - 3 * t) / r**3, a * (15 * t - 3) / r**5])
    vals = z[:, :2, 0]
    axis = weight @ vals
    correction = second @ (vals - static) - ((K * RADIUS) ** 2 / 2) * axis
    # Evaluate the same residual one radius to either side of the axis.
    # The two horizontal shifts give the same xx component by symmetry.
    shifted = np.hypot(b, K * RADIUS)
    ray = residual(
        a, shifted, eps, cutoff=tail / a, order=order, scale=min(1, 6 / np.sqrt(abs(eps)))
    )
    share = (b / shifted) ** 2
    ray_x = ray[:, :2, 0] * share[:, None] + ray[:, :2, 1] * (1 - share[:, None])
    return SCALE * np.stack([axis, correction, weight @ pic[:, :2, 0], weight @ ray_x]) * [1, a]


def static_image(height, eps, order=28):
    """Exact ring-minus-axis Laplace correction, independent of spectral quadrature.

    Integrate by parts onto both currents, which have zero endpoint traces.
    One angular average of 1/R is the complete elliptic integral K(m).
    """
    a = RADIUS
    if height <= a:
        raise ValueError("positive clearance required")
    t, w = roots_legendre(order)
    theta, wt = roots_legendre(2 * order)
    delta = 2 * (height - a)
    cuts = [0] + list(delta * 2 ** np.arange(0, np.log2(LENGTH / delta))) + [LENGTH]
    half = np.diff(cuts)[:, None] / 2
    d = (np.asarray(cuts[:-1])[:, None] + (t + 1) * half).reshape(-1, 1)
    # Analytic autocorrelation of the derivative current.
    span = LENGTH - d
    corr = (K / NORM) ** 2 * (span * np.cos(K * d) - np.sin(K * span) / K) / 2
    c = np.cos((theta + 1) * np.pi / 2)
    s = np.sqrt(4 * height**2 + a**2 + 4 * height * a * c)
    ds = 2 * height * (2 * height + a * c) / s
    r = np.hypot(d, s + a)
    dr = (s + a) * ds / r**2
    m = 4 * s * a / r**2
    dm = ds / s - 2 * dr
    avg = 2 * ellipk(m) / (np.pi * r)
    deriv = dm * (ellipe(m) / (1 - m) - ellipk(m)) / (np.pi * r) - avg * dr
    r0 = np.hypot(d, 2 * height)
    diff = np.column_stack(
        [
            (avg @ wt) / 2 - 1 / r0[:, 0],
            (deriv @ wt) / 2 + 4 * height**2 / r0[:, 0] ** 3,
        ]
    )
    gamma = (eps - 1) / (eps + 1)
    return 2j * gamma * SCALE / K**3 * ((half * w).ravel() * corr[:, 0]) @ diff


def transform(q):
    """Exact transform of (cos(Kt)-cos(HALF))/(1-cos(HALF))."""
    x = HALF * q
    return (LENGTH / NORM) * (
        (np.sinc((x - HALF) / np.pi) + np.sinc((x + HALF) / np.pi)) / 2
        - np.cos(HALF) * np.sinc(x / np.pi)
    )


@dataclass(frozen=True)
class Flux:
    free: float
    air: float
    soil_prop: float
    soil_evan: float
    ring: np.ndarray
    axis: np.ndarray
    image_delta: np.ndarray
    static_delta: np.ndarray

    @property
    def transmitted(self):
        return self.air + self.soil_prop + self.soil_evan

    def work(self, z):
        return self.free + 0.5 * z[0].real


def tube(height, eps, *, order=18, tail=36, resolve=None):
    """Independent ring and axis reactions plus downward flux from transmitted E,H.

    Each impedance pair is the reflected value and its log-height derivative.
    The flux uses real wave admittances on the *soil* side on both paths.
    """
    if height <= RADIUS:
        raise ValueError("positive clearance required")
    xmax = tail / (2 * K * (height - RADIUS))
    step = resolve * order / (K * LENGTH) if resolve else None
    mu, u, wt, rs, rp = rays(order, eps, xmax, step)
    evan = mu.imag < 0
    soil = np.sqrt(eps - 1 + mu**2)
    tm = 2 * soil / (eps * mu + soil)
    te = 2 * mu / (mu + soil)
    # Fresnel factors for tangential E. Incident TM projection adds |μ|².
    flux_te = soil.real * abs(te) ** 2 / abs(mu)
    flux_tm = (eps / soil).real * abs(tm) ** 2 * abs(mu) ** 3
    pref = SCALE * wt
    count = np.ceil(order + 0.55 * K * (LENGTH + 2 * RADIUS) * u).astype(int)
    ring, axis, pic, static = np.zeros((4, 2), complex)
    free = air = prop = near = 0.0
    for start in range(0, len(mu), order):
        sl = slice(start, start + order)
        n = count[sl].max()
        idx = np.arange(start, min(start + order, len(mu)))[:, None]
        c = np.cos((np.arange(n) + 0.5) * (np.pi / (2 * n)))
        m, q = mu[idx], u[idx] * c
        s2, c2 = 1 - c**2, c**2
        phase = np.exp(-2j * K * height * m)
        # Never evaluate an overflowing I0 times an underflowing exponential.
        z = K * RADIUS * np.sqrt(np.maximum(0, q**2 - 1))
        phi = np.where(q > 1, i0e(z), j0(K * RADIUS * np.sqrt(np.maximum(0, 1 - q**2))))
        ring_phase = phi**2 * np.exp(2 * z - 2j * K * height * m)
        sq = transform(q) ** 2
        fac = pref[idx] / n * sq
        direct = fac * (s2 * rs[idx] - c2 * m**2 * rp[idx])
        factor = -2j * K * height * m

        def both(value):
            return np.array([value.sum(), (value * factor).sum()])

        ring += both(direct * ring_phase)
        axis += both(direct * phase)
        pic += both(fac * (-s2 - c2 * m**2) * (ring_phase - phase))
        if evan[start]:
            # The Laplace kernel uses u=x throughout 0..∞. Reuse the
            # x panels, replacing the dynamic radial factor sqrt(1+x²).
            q0 = -m.imag * c
            z0 = K * RADIUS * q0
            f = i0e(z0) ** 2 * np.exp(2 * z0 + factor) - phase
            static += both(pref[idx] / n * transform(q0) ** 2 * q0**2 * f)
            near += (
                (abs(fac) / 4) * ring_phase.real * (s2 * flux_te[idx] + c2 * flux_tm[idx])
            ).sum()
        else:
            weight = abs(fac) * phi**2
            free += (weight / 2 * (s2 + c2 * m.real**2)).sum()
            air += (
                (weight / 4)
                * (
                    s2 * abs(1 + rs[idx] * phase) ** 2
                    + c2 * m.real**2 * abs(1 - rp[idx] * phase) ** 2
                )
            ).sum()
            prop += ((weight / 4) * (s2 * flux_te[idx] + c2 * flux_tm[idx])).sum()

    gamma = (eps - 1) / (eps + 1)
    return Flux(free, air, prop, near, ring, axis, gamma * pic, gamma * static)
