"""Shared angular quadrature for an air / nonmagnetic half-space interface.

Use exp(+j omega t). A downward source has phase exp(j k (u d.r - mu z)).
On the evanescent axis mu=-jx, x>0. The weights carry dx (without j) or
dmu times the azimuthal mean. Both members of each opposite pair stay in
the same batch even for very large rings.
"""

from dataclasses import dataclass
from numbers import Complex

import numpy as np


@dataclass(frozen=True, eq=False)
class Batch:
    mu: np.ndarray  # complex128, (N,), positive real or negative imaginary
    u: np.ndarray  # float64, (N,), magnitude of the transverse wave vector / k
    d: np.ndarray  # float64, (N,2), horizontal unit directions
    weights: np.ndarray  # float64, (N,), positive real quadrature weights
    opposite: np.ndarray  # intp, (N,), row at the opposite azimuth
    evanescent: bool


def permittivity(eps):
    """PEC is None. The lower medium must have a passive, fixed permittivity."""
    if eps is None:
        return None
    if isinstance(eps, bool) or not isinstance(eps, Complex):
        raise ValueError("ground permittivity must be a fixed number")
    eps = complex(eps)
    if not np.isfinite(eps) or eps.real < 1 or eps.imag > 0:
        raise ValueError("ground permittivity needs finite real part >= 1 and imaginary part <= 0")
    return eps


def fresnel(eps, mu):
    """TE/TM reflection amplitudes and transmitted power weights for B^-.

    For either wave admittance y (v or v/eps), transmission into the lower
    medium has weight 4 |mu| Re(y) / |mu + y|². This includes the wave
    interference in the evanescent band and stays regular at v=0.
    """
    eps = permittivity(eps)
    mu = np.asarray(mu)
    if mu.ndim != 1 or mu.dtype.kind not in "iufc":
        raise ValueError("expected a vector of vertical wave numbers")
    mu = np.asarray(mu, dtype=np.complex128)
    if not np.isfinite(mu).all() or not np.all(
        ((mu.real == 0) & (mu.imag <= 0)) | ((mu.imag == 0) & (mu.real >= 0) & (mu.real <= 1))
    ):
        raise ValueError("mu must lie in [0,1] or on the negative imaginary axis")
    reflection = np.empty((len(mu), 2), dtype=np.complex128)
    transmission = np.empty((len(mu), 2), dtype=np.float64)
    if eps is None:
        reflection[:] = (-1, 1)
        transmission.fill(0)
    elif eps == 1:
        reflection.fill(0)
        transmission[:] = (mu.imag == 0)[:, None]
    else:
        # A lossless medium on the far side of the branch has the
        # downward-decaying root. Do not rely on a signed zero in sqrt.
        root = np.sqrt((eps - 1) + mu * mu)
        v = root.real - 1j * abs(root.imag)
        for pol, y in enumerate((v, v / eps)):
            denom = mu + y
            reflection[:, pol] = (mu - y) / denom
            transmission[:, pol] = 4 * (abs(mu) / abs(denom)) * (y.real / abs(denom))
    return reflection, transmission


def _tube_bounds(tube):
    """Coordinate extrema per panel before translation, including the rim.

    For a fixed azimuth the arclength derivative equals the unit tangent
    times 1 - radius * (curvature projected onto the radial direction).
    The factor is strictly positive. Each tangent component on a panel
    (at most a quarter circle) can change sign only once, at the same
    arclength for every azimuth.
    """
    end, tangent, e, f = tube.frame(np.arange(tube.panels), 1)
    start_radius = tube.a * np.hypot(tube.e1, tube.e2)
    end_radius = tube.a * np.hypot(e, f)
    low = np.minimum(tube.origin - start_radius, end - end_radius)
    high = np.maximum(tube.origin + start_radius, end + end_radius)
    curvature = np.hypot(*tube.curvature.T)
    turn = curvature * tube.length
    rows, axes = np.nonzero((np.signbit(tube.tangent) != np.signbit(tangent)) & (turn[:, None] > 0))
    if len(rows):
        # Solve t cos(theta) + n sin(theta) = 0 on [0, pi/2].
        v, w = (tube.curvature[rows] / curvature[rows, None]).T
        n = v * tube.e1[rows, axes] + w * tube.e2[rows, axes]
        angle = np.arctan2(abs(tube.tangent[rows, axes]), abs(n))
        fraction = np.minimum(angle / turn[rows], 1)
        center = tube.frame(rows, fraction)[0][np.arange(len(rows)), axes]
        low[rows, axes] = np.minimum(low[rows, axes], center - tube.a)
        high[rows, axes] = np.maximum(high[rows, axes], center + tube.a)
    return low, high
