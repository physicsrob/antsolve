"""Generate the historical NEC-2 modified Sommerfeld integral tables."""

import cmath
import math
from functools import lru_cache

import torch

from ..profile import NEC2
from ._integrate import add, romberg, shanks
from ._special import cylindrical
from .table import DR, DT, NR, NT, R0, T0, GroundTable

_K = NEC2.two_pi
_K_SQ = _K * _K
_PTP = 0.6283185308


def _hankel_root(lam, k):
    """Vertical propagation factor on the Hankel integration contour."""
    diff = lam - k
    root = cmath.sqrt(lam + k) * cmath.sqrt(diff)
    return -root if diff.real < 0 and diff.imag >= 0 else root


def _bessel_root(squared):
    root = cmath.sqrt(squared)
    return complex(0, -abs(root.imag)) if root.real == 0 else root


class _Medium:
    """Constants shared by all contours of one table, in exp(-jwt) convention."""

    def __init__(self, epsc):
        self.k1sq = q = _K_SQ * epsc.conjugate()
        self.k1 = cmath.sqrt(q)
        self.tkmag = 100 * abs(self.k1)
        self.tsmag = (100 * self.k1 * self.k1.conjugate()).real
        self.cksm = _K_SQ / (q + _K_SQ)
        self.ct1 = 0.5 * (q - _K_SQ)
        self.ct2 = 0.125 * (q * q - _K_SQ * _K_SQ)
        self.ct3 = 0.0625 * (q * q * q - _K_SQ * _K_SQ * _K_SQ)

    def integrand(self, rho, zph, hankel):
        """SAOA. The sample function includes d(lambda)/dt of its segment."""
        k1, k1sq, cksm = self.k1, self.k1sq, self.cksm

        def sample(lam, delta):
            b0, bp = cylindrical(lam * rho, hankel)
            if hankel:
                g1 = _hankel_root(lam, k1)
                g2 = _hankel_root(lam, _K)
            else:
                b0 *= 2
                bp *= 2
                g1 = _bessel_root(lam * lam - k1sq)
                g2 = _bessel_root(lam * lam - _K_SQ)

            # At large |lambda| use SOMNEC's expansion to avoid subtracting
            # nearly equal propagation factors on the same sheet.
            if (lam * lam.conjugate()).real < self.tsmag or (
                lam.imag >= 0 and _K <= lam.real <= k1.real
            ):
                dg = g2 - g1
            else:
                inv = 1 / (lam * lam)
                sign = -1 if lam.imag >= 0 and lam.real < _K else 1
                dg = sign * ((self.ct3 * inv + self.ct2) * inv + self.ct1) / lam
            den2 = cksm * dg / (g2 * (k1sq * g2 + _K_SQ * g1))
            den1 = 1 / (g1 + g2) - cksm / g2
            common = delta * lam * cmath.exp(-g2 * zph)
            sixth = common * b0 * den1 / k1
            common *= den2
            bp /= rho
            fourth = common * lam * bp
            return (
                -common * lam * (bp + b0 * lam),
                common * g2 * g2 * b0,
                -fourth * g2 * rho,
                fourth,
                common * b0,
                sixth,
            )

        return sample

    def bessel(self, sample, distance):
        inv = 1 / distance
        end = complex(inv, -inv)
        if inv > self.tkmag:
            split = complex(0.1, -0.1) * self.tkmag
            seed = add(romberg(sample, 0j, split), romberg(sample, split, end))
        else:
            seed = romberg(sample, 0j, end)
        return shanks(sample, end, _PTP * inv, seed)

    def hankel(self, sample, rho, zph):
        """EVLUA contours for small elevation angles."""
        p1, p2, p3 = 0.4j * _K, (0.6 - 0.2j) * _K, (1.02 - 0.2j) * _K
        seed = [-x for x in add(romberg(sample, p1, p2), romberg(sample, p2, p3))]
        slope = rho / zph if zph > 0.001 * rho else 1000.0
        length = _PTP / max(rho, zph)
        left = complex(-1, slope) * length / math.sqrt(1 + slope * slope)
        right = -left.conjugate()
        partial = shanks(sample, p1, left, seed)

        # The positive half contour passes either between the branch cuts
        # or below the branch points, depending on separation and slope.
        between = rho * (self.k1.real - _K) >= 2 * _K and rho >= 1e-10
        if between and zph >= 1e-10:
            projection = complex(-zph, rho) * (self.k1 - p3)
            between = -projection.real <= (4 * rho / zph) * abs(projection.imag)
        if between:
            a = self.k1 - (0.1 + 0.2j)
            b = a + 0.2
            up = complex(0, length)
            partial = shanks(sample, a, up, partial)
            seed = [x - y for x, y in zip(romberg(sample, a, b, initial=1), partial)]
            partial = shanks(sample, p3, up, seed)
            return shanks(sample, b, right, partial)
        corner = complex(max(self.k1.real * 1.01, _K + 1), 0.99 * self.k1.imag)
        step = (corner - p3) * length / abs(corner - p3)
        return shanks(sample, p3, step, [-x for x in partial], corner, right)

    def fields(self, r, theta):
        rho = r * math.cos(theta)
        zph = r * math.sin(theta)
        if rho < 1e-7:
            rho = 1e-8
        if zph < 1e-7:
            zph = 0.0
        hankel = zph < 2 * rho
        sample = self.integrand(rho, zph, hankel)
        if hankel:
            a = self.hankel(sample, rho, zph)
        else:
            a = self.bessel(sample, max(rho, zph))
        # EVLUA converts back to NEC's exp(+jwt). SOMNEC removes the
        # outgoing spherical phase and range before storing the fields.
        a[5] *= self.k1
        scale = -4.77147j * r / cmath.exp(-1j * _K * r)
        return (
            (self.k1sq * a[2]).conjugate() * scale,
            (self.k1sq * (a[1] + _K_SQ * a[4])).conjugate() * scale,
            (_K_SQ * (a[0] + a[5])).conjugate() * scale,
            -(_K_SQ * (a[3] + a[5])).conjugate() * scale,
        )


def _origin(epsc):
    """The analytic r=0 row, including the vertical limit."""
    c2 = -188.370j * (epsc - 1) / (epsc + 1)
    c1 = c2 / (epsc + 1)
    ezv = epsc * c1
    theta = 0.0
    for _ in range(NT[0] - 1):
        c = math.cos(theta)
        t1 = (1 - math.sin(theta)) / c
        t2 = t1 / c
        yield ezv * t1, ezv, c1 * (t2 - 1) + c2, c1 * t2 - c2
        theta += DT[0]
    erh = c2 - 0.5 * c1
    yield 0j, ezv, erh, -erh


@lru_cache(maxsize=8)
def _regions(epsc):
    """Cache only immutable scalar rows. Each caller owns its torch storage."""
    medium = _Medium(epsc)
    regions = []
    for k in range(3):
        rows = []
        r = R0[k]
        for _ in range(NR[k]):
            if r == 0:
                rows.append(tuple(_origin(epsc)))
            else:
                theta = T0[k]
                values = []
                for _ in range(NT[k]):
                    values.append(medium.fields(r, theta))
                    theta += DT[k]
                rows.append(tuple(values))
            r += DR[k]
        regions.append(tuple(rows))
    return tuple(regions)


def generate(eps_r: float, conductivity_s_m: float, frequency_mhz: float) -> GroundTable:
    """Build an NEC-2 ground table for a fixed medium and frequency.

    For nonnegative conductivity SOMNEC computes the imaginary permittivity
    from wavelength. A negative argument directly supplies the imaginary
    part of the relative permittivity, in which case the frequency is unused.
    """
    eps, sigma = float(eps_r), float(conductivity_s_m)
    if not math.isfinite(eps) or eps <= 0 or not math.isfinite(sigma):
        raise ValueError("expected positive finite relative permittivity and finite conductivity")
    if sigma < 0:
        epsc = complex(eps, sigma)
    else:
        mhz = float(frequency_mhz)
        if not math.isfinite(mhz) or mhz <= 0:
            raise ValueError("expected positive finite frequency in MHz")
        epsc = complex(eps, -sigma * NEC2.wavelength(mhz) * NEC2.soil_loss)
    if not math.isfinite(epsc.imag):
        raise ValueError("nonfinite complex permittivity")
    regions = tuple(torch.tensor(a, dtype=torch.complex128, device="cpu") for a in _regions(epsc))
    return GroundTable(epsc, regions)
