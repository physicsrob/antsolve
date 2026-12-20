"""Three versions of the open-tube spectral integral in the same modal space."""

import numpy as np
from scipy import fft, special

from ...galerkin import reference
from .annulus import LENGTH, METAL, bare, sensitivities, sheet

RHO = 2 * METAL / LENGTH
PI, ETA = np.pi, reference.ETA


def _dynamic(q, kappa, d, eps):
    """Exact TM field of a cylindrical current sheet in an infinite jacket."""
    # A positive imaginary detour in q selects outward radiation and passes
    # above any bound surface wave pole under the e^(+jwt) convention.
    x = RHO * np.sqrt(q**2 - kappa**2)
    y = RHO * np.sqrt(q**2 - eps * kappa**2)
    i, k = special.ive, special.kve
    outer = k(1, d * x) / k(0, d * x) / x
    num = eps * k(1, d * y) / y - outer * k(0, d * y)
    den = eps * i(1, d * y) / y + outer * i(0, d * y)
    t = num / den * i(0, y) / k(0, y) * np.exp(-(d - 1) * (y + abs(y.real)))
    inside = i(1, x) / i(0, x) / x
    across = eps * (t * i(1, y) / i(0, y) - k(1, y) / k(0, y)) / (1 + t) / y
    return -1 / (2 * PI * (q * RHO) ** 2 * (inside - across))


class Spectrum:
    """Integrate q=pL/2 using a fixed grid above the radiation branch."""

    def __init__(self, modes=96, cutoff=8192, order=16):
        self.n = reference.orders(modes)
        if cutoff < 16 or cutoff % 8:
            raise ValueError("use complete panels")
        t, w = special.roots_legendre(order)
        q = (np.arange(12, cutoff, 8)[:, None] + 4 * t).ravel()
        self.q = q
        self.w = np.tile(4 * w, cutoff // 8 - 1)
        self.j = reference.odd_bessels(modes, q)

    def _gram(self, kernel):
        j = self.j
        return (j * (self.w * kernel.real)) @ j.T + 1j * ((j * (self.w * kernel.imag)) @ j.T)

    def static(self, d, eps, *, derivatives=False):
        """Static correction, optionally with variational gradients and heat."""
        if d < 1:
            raise ValueError("outer radius must include metal")
        if d == 1:
            # Taking the short-wave limit first would leave a spurious tail.
            # The thickness gradient at zero is singular for open rims.
            if derivatives:
                raise ValueError("need positive thickness for the rim derivative")
            return np.zeros((len(self.n), len(self.n)))
        t, w = special.roots_legendre(48)
        u = (1 + t) / 2
        q, w = 8 * u**4, 16 * w * u**3
        j = special.jv(self.n[:, None], q)
        all_q = np.r_[q, self.q]
        x = all_q * RHO

        def integrate(values, asymptote):
            # For large q the sheet response approaches asymptote/(2 rho q).
            # Integrate that term to infinity using Bessel orthogonality.
            r = values - asymptote / (2 * x)
            gram = (j * (w * r[: len(q)])) @ j.T + self._gram(r[len(q) :])
            gram[np.diag_indices(len(self.n))] += asymptote / (4 * RHO * self.n)
            return -gram / (2 * PI)

        ratio = 2 / (1 + eps)
        correction = integrate(sheet(x, d, eps) - bare(x), ratio - 1)
        if not derivatives:
            return correction
        de, dd, heat = sensitivities(x, d, eps)
        return (
            correction,
            integrate(de, -(ratio**2) / 2),
            integrate(dd, 0),
            integrate(heat, ratio.imag),
        )

    def _dynamic_integral(self, kappa, d, eps, height):
        t, weight = special.roots_legendre(96)
        q = 4 * (1 + t) + 1j * height * (1 - t**2)
        w = weight * (4 - 2j * height * t)
        j = special.jv(self.n[:, None], q)
        ratio = 2 / (1 + eps)

        def remainder(p):
            return _dynamic(p, kappa, d, eps) + ratio / (4 * PI * RHO * p)

        integral = (j * (w * remainder(q))) @ j.T + self._gram(remainder(self.q))
        integral[np.diag_indices(len(self.n))] -= ratio / (8 * PI * RHO * self.n)
        return integral

    def impedance(self, ratio, *, static=0, dynamic=None, height=0.9):
        kappa = PI * ratio
        if dynamic is not None:
            d, eps = dynamic
            if d < 1:
                raise ValueError("outer radius must include metal")
            if d > 1:
                return self.scale(ratio, self._dynamic_integral(kappa, d, eps, height))

        q = self.q
        free = bare(RHO * np.sqrt(q**2 - kappa**2)) / (2 * PI)
        regular = (kappa**2 / q**2 - 1) * free + 1 / (4 * PI * RHO * q)
        high = (self.j * (self.w * regular)) @ self.j.T
        return reference.operator(kappa, high + static, 48, rho=RHO)

    def scale(self, ratio, matrix):
        return 1j * ETA / ratio * self.n[:, None] * self.n * matrix


def response(matrix, gap, modes=None):
    count = modes or len(matrix)
    source = reference.excitation(count, fraction=gap / LENGTH)
    c = np.linalg.solve(matrix[:count, :count], source)
    return source @ c, c


def radiation(ratio, c):
    """Full sphere far-field quadrature independent of the matrix integration."""
    kappa = PI * ratio
    u, weight = special.roots_legendre(32)
    sine = np.sqrt(1 - u**2)
    count = 2 * len(c) + 32
    v = (np.arange(count) + 0.5) * (PI / count)
    coeff = np.zeros(count, complex)
    coeff[: 2 * len(c) : 2] = (-1) ** np.arange(len(c)) * c / 2
    current = fft.dst(coeff, type=3)
    axial = np.cos(kappa * np.outer(u, np.cos(v))) @ (current * np.sin(v)) * (PI / count)
    ring = special.j0(kappa * RHO * sine)
    field = 1j * ETA * kappa / (4 * PI) * sine * ring * axial
    return PI / ETA * (weight @ abs(field) ** 2)
