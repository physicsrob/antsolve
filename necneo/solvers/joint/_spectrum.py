"""Shared angular quadrature for an air / nonmagnetic ground interface.

Use exp(+j omega t). A downward source has phase exp(j k (u d.r - mu z)).
On the evanescent axis mu=-jx, x>0. The weights carry dx (without j) or
dmu times the azimuthal mean. Both members of each opposite pair stay in
the same batch even for very large rings.
"""

from dataclasses import dataclass
from functools import lru_cache
from math import hypot, pi
from numbers import Complex, Integral, Real

import numpy as np

from . import _layer_modes
from .layers import _Stack

_MAX_MU = np.sqrt(np.finfo(float).max) / 2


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
    if eps is None or isinstance(eps, _Stack):
        return eps
    if isinstance(eps, bool) or not isinstance(eps, Complex):
        raise ValueError("ground permittivity must be a fixed number")
    try:
        eps = complex(eps)
    except OverflowError as error:
        raise ValueError("ground permittivity is outside numerical range") from error
    if not np.isfinite(eps) or eps.real < 1 or eps.imag > 0:
        raise ValueError("ground permittivity needs finite real part >= 1 and imaginary part <= 0")
    return eps


def _weak_contrast(eps):
    return eps is not None and eps != 1 and max(eps.real - 1, -eps.imag) < 0.05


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
    if np.any(mu.imag < -_MAX_MU):
        raise ValueError("vertical wave number outside numerical range")
    if isinstance(eps, _Stack):
        return _layer_modes.fresnel(eps, mu)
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
        with np.errstate(over="ignore", invalid="ignore", divide="ignore"):
            for pol, y in enumerate((v, v / eps)):
                denom = mu + y
                reflection[:, pol] = (mu - y) / denom
                transmission[:, pol] = 4 * (abs(mu) / abs(denom)) * (y.real / abs(denom))
            if _weak_contrast(eps):
                # mu - v = (1 - eps)/(mu + v). Avoid losing the entire
                # coefficient far from grazing when eps is near air.
                difference = (1 - eps) / (mu + v)
                reflection[:, 0] = difference / (mu + v)
                reflection[:, 1] = ((eps - 1) * mu + difference) / (eps * mu + v)
        if not (np.isfinite(reflection).all() and np.isfinite(transmission).all()):
            raise ValueError("ground Fresnel coefficients outside numerical range")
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


_MAX_PROP = 131072
_MAX_TOTAL = 262144
_BATCH_PAIRS = 128
_TOL = 128 * np.finfo(np.float64).eps


@dataclass(frozen=True)
class _Extent:
    # Distances in air radians. span[j] encloses the first j+1 panels,
    # in order of increasing minimum height above the plane.
    heights: np.ndarray
    span: np.ndarray
    top: float
    minimum_sum: float

    def active_span(self, x, tail):
        # A pair involving a higher panel is attenuated by at least exp(-tail).
        # This controls quadrature density only. No currents are removed here.
        limit = tail / x - self.heights[0]
        i = np.searchsorted(self.heights, limit, side="right") - 1
        return self.span[np.maximum(i, 0)]


def _coordinates(values, name, n=None):
    a = np.asarray(values)
    if a.ndim != 2 or a.shape[1] != 3 or not len(a) or (n is not None and len(a) != n):
        raise ValueError(f"ground {name} must have shape (N, 3)")
    if a.dtype.kind not in "fiu" or not np.isfinite(a).all():
        raise ValueError(f"ground {name} must be finite real coordinates")
    return np.asarray(a, dtype=np.float64)


def _extent(bodies, shifts, k, points):
    from .round import RoundTube
    from .types import Surface

    shifts = _coordinates(shifts, "shifts", len(bodies))
    # Common horizontal translations cancel from all phases in the
    # interaction. Remove them before adding the local geometry.
    anchor = np.array([*shifts[0, :2], 0.0])
    boxes = []
    for body, shift in zip(bodies, shifts - anchor, strict=True):
        if isinstance(body, RoundTube):
            low, high = _tube_bounds(body)
            scale = max(body.a, body.length.max())
        elif isinstance(body, Surface):
            xyz = body.xyz
            low, high = xyz.min(1), xyz.max(1)
            scale = 0
        else:
            raise TypeError("ground requires a triangular surface or circular tube")
        scale = max(scale, abs(shift[2]), abs(high[:, 2]).max())
        low, high = low + shift, high + shift
        if low[:, 2].min() <= _TOL * scale:
            raise ValueError("all metal must have resolvable positive clearance above ground z=0")
        boxes.append((low, high))
    minimum = min(low[:, 2].min() for low, _ in boxes)
    if points is not None:
        xyz = _coordinates(points, "probes")
        if xyz[:, 2].min() <= 0:
            raise ValueError("ground observation points must lie above z=0")
        boxes.append((xyz.min(0, keepdims=True) - anchor, xyz.max(0, keepdims=True) - anchor))
    low, high = (np.concatenate(rows) for rows in zip(*boxes, strict=True))
    idx = np.argsort(low[:, 2])
    heights = low[idx, 2] * k
    xy = np.maximum.accumulate(high[idx, :2], axis=0) - np.minimum.accumulate(low[idx, :2], axis=0)
    span = np.hypot(*xy.T) * k
    top = float(high[:, 2].max() * k)
    # The near-field case can have a probe much closer to z=0 than any
    # conductor. Two observation points never interact with one another.
    minimum_sum = float(minimum * k + heights[0])
    if not (0 < minimum_sum < np.inf and np.isfinite(span[-1]) and 0 < top < np.inf):
        raise ValueError("ground coordinates or frequency are outside numerical range")
    return _Extent(heights, span, top, minimum_sum)


def _edges(eps, stop, first, evanescent):
    """Resolve grazing and, on the x axis, the lower-medium square root."""
    branch = None
    if eps is not None and eps != 1:
        # The TM Fresnel transition is often much narrower than the TE one.
        first = min(first, abs(np.sqrt(eps - 1) / eps))
    # In weak contrast, contributions of order sqrt(|eps - 1|) from
    # opposite sides of grazing cancel to give a field of order |eps - 1|.
    weak = _weak_contrast(eps)
    if weak:
        first *= 0.5
    ends = {0.0, stop}
    if not first > 0:
        raise ValueError("unresolved Fresnel transition")
    while first < stop:
        ends.add(first)
        first *= 2 if weak else 4
    if (
        evanescent
        and eps is not None
        and eps.real > 1
        and (weak or -eps.imag < 0.2 * (eps.real - 1))
    ):
        branch = np.sqrt(eps.real - 1)
        width = -eps.imag / (2 * branch)
        if weak:
            root = np.sqrt(eps - 1)
            branch, width = root.real, -root.imag
        if branch <= stop:
            # A nearby geometric cut can leave the square-root map on
            # a sliver and the adjoining Gauss panel effectively singular.
            # Keep the branch and the loss-dependent cuts in charge here.
            ends = {q for q in ends if q == stop or abs(q - branch) >= branch / 8}
            ends.add(branch)
        # Small loss rounds the branch at width |Im eps|/(2*branch).
        while _TOL * branch < width < branch / 2:
            for t in (branch - width, branch + width):
                if 0 < t < stop:
                    ends.add(t)
            width *= 4 if weak else 8
    return sorted(ends), branch


@lru_cache(maxsize=19)
def _gauss(n):
    t, w = np.polynomial.legendre.leggauss(n)
    return (t + 1) * 0.5, w * 0.5


def _too_large():
    raise ValueError(
        "ground angular integration exceeds the supported ray count "
        f"({_MAX_PROP} propagating or {_MAX_TOTAL} total). "
        "Check the size and clearance of the model and the distances to probes."
    )


def _rule(extent, eps, order, *, evanescent, budget):
    # Propagating angle is elevation, so both horizontal and vertical
    # phases are smooth at zenith. Evanescent x is |mu|, with a tail
    # set by the smallest source + receiver height.
    tail = 18 + 1.3 * order
    if evanescent:
        stop = tail / extent.minimum_sum
        first = min(1, 1 / extent.top)
    else:
        stop, first = pi / 2, pi / 2
    if not (0 < stop <= _MAX_MU):
        raise ValueError("ground integration outside numerical range")
    stack = eps if isinstance(eps, _Stack) else None
    ends, branch = _edges(stack.substrate if stack else eps, stop, first, evanescent)
    t, w = _gauss(order)
    if stack:
        # Endpoint values of each Lagrange polynomial at the Gauss
        # abscissae. The right endpoint signs alternate, ending at +.
        right = np.sqrt(w * t / (1 - t))
        right[-2::-2] *= -1
        extrapolate = np.stack((right[::-1], right))
    rays = 0
    nodes = []
    for lo, hi in zip(ends, ends[1:]):
        while lo < hi:
            if evanescent:
                phase = extent.active_span(lo, tail) if lo else extent.span[-1]
            else:
                phase = hypot(extent.span[-1], 2 * extent.top)
            # Limit phase change per Gauss panel. The height envelope can
            # only shrink as x grows. Stretch cells next to a branch root.
            factor = 0.5 if branch in (lo, hi) else 1
            step = min(hi - lo, 0.75 * order * factor / phase) if phase else hi - lo
            if hi == branch and step < hi - lo < 1.5 * step:
                step = (hi - lo) / 2
            upper = hi if step == hi - lo else min(hi, lo + step)
            if not upper > lo:
                _too_large()
            while True:
                h = upper - lo
                if branch == lo:
                    q, weight = lo + h * t**2, 2 * h * w * t
                elif branch == upper:
                    q, weight = upper - h * t**2, 2 * h * w * t
                else:
                    q, weight = lo + h * t, h * w
                if evanescent:
                    mu, u = -1j * q, np.hypot(1, q)
                    span = extent.active_span(q, tail)
                else:
                    mu, u = np.sin(q).astype(np.complex128), np.cos(q)
                    weight = weight * u
                    span = extent.span[-1]
                if not stack:
                    break
                ends_mu = (-1j * lo, -1j * upper) if evanescent else (np.sin(lo), np.sin(upper))
                if branch == upper:
                    ends_mu = ends_mu[::-1]
                if _layer_modes.resolved(stack, mu, *ends_mu, extrapolate):
                    break
                if not lo < lo + h / 2 < upper:
                    raise ValueError("unresolved ground layer resonance")
                upper = lo + h / 2
            # Fourier bandwidth of the translation factor is k*u*span,
            # with up to three more harmonics from the dyad and its slope.
            # Sample past the transition to the decaying Bessel tail.
            pairs = np.ceil((order + 3 + 1.4 * u * span) / 2)
            rays += 2 * pairs.sum()
            if rays > budget:
                _too_large()
            nodes.append((mu, u, weight, pairs.astype(np.intp)))
            lo = upper
    return tuple(np.concatenate(cols) for cols in zip(*nodes, strict=True))


def _rules(bodies, k, eps, shifts, order, points, propagating_only):
    if not isinstance(propagating_only, (bool, np.bool_)):
        raise ValueError("propagating_only must be a boolean")
    if isinstance(order, bool) or not isinstance(order, Integral) or not 6 <= order <= 24:
        raise ValueError("ground order must be an integer from 6 through 24")
    if isinstance(k, bool) or not isinstance(k, Real) or not 0 < k < np.inf:
        raise ValueError("ground requires a finite positive wave number")
    eps = permittivity(eps)
    with np.errstate(over="ignore", invalid="ignore"):
        extent = _extent(bodies, shifts, float(k), points)
        prop = _rule(extent, eps, int(order), evanescent=False, budget=_MAX_PROP)
        if propagating_only or eps == 1:
            return (prop,)
        available = _MAX_TOTAL - int(2 * prop[-1].sum())
        evan = _rule(extent, eps, int(order), evanescent=True, budget=available)
        return prop, evan


def validate(bodies, k, eps, shifts, order, *, points=None, propagating_only=False):
    """Check all clearances, numerical inputs and workloads before assembly."""
    _rules(bodies, k, eps, shifts, order, points, propagating_only)


def counts(bodies, k, eps, shifts, order, *, points=None, propagating_only=False):
    """Count propagating and evanescent directions without expanding the rings."""
    rules = _rules(bodies, k, eps, shifts, order, points, propagating_only)
    prop = int(2 * rules[0][-1].sum())
    evan = int(2 * rules[1][-1].sum()) if len(rules) > 1 else 0
    return prop, evan


def batches(bodies, k, eps, shifts, order, *, points=None, propagating_only=False):
    """Yield complete opposite pairs, propagating first. At most 256 rays at once."""
    rules = _rules(bodies, k, eps, shifts, order, points, propagating_only)
    for ev, (mu, u, w, pairs) in enumerate(rules):
        ends = np.cumsum(pairs)
        starts = ends - pairs
        for first in range(0, ends[-1], _BATCH_PAIRS):
            j = np.arange(first, min(first + _BATCH_PAIRS, ends[-1]))
            ring = np.searchsorted(ends, j, side="right")
            phi = pi * (j - starts[ring] + 0.5) / pairs[ring]
            directions = np.empty((2 * len(j), 2))
            directions[::2] = np.column_stack((np.cos(phi), np.sin(phi)))
            directions[1::2] = -directions[::2]
            i = np.repeat(ring, 2)
            yield Batch(
                mu[i], u[i], directions, w[i] / (2 * pairs[i]), np.arange(len(i)) ^ 1, bool(ev)
            )
