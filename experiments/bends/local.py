"""Real outward power of regions bounded by cuts through straight hollow tubes.

Use the integrated EFIE on whole panels and recover the boundary terms from a
separate quadrature of scalar potential on the cut rings. See local.md.
"""

from dataclasses import dataclass
from functools import lru_cache
from math import pi

import numpy as np

ETA = 376.73


@dataclass(frozen=True)
class Flux:
    region: str
    half: float  # m
    input: float  # real W from the imposed field in this region
    weak: float  # W from panel reaction before restoring the seam
    seam: float  # W from the oriented ring terms

    @property
    def flux(self):
        return self.weak + self.seam

    @property
    def error(self):
        return self.flux - self.input


@lru_cache(maxsize=32)
def _rule(order):
    x, w = np.polynomial.legendre.leggauss(order)
    return (1 + x) / 2, w / 2


def _divergence(solution):
    """Panel mean of ∂s I + ∂φ H in the unnormalized real Fourier basis, A/m."""
    tube = solution.tube
    q = (solution.axial[:, 1] - solution.axial[:, 0]) / tube.length[:, None]
    order = np.arange(1, q.shape[1] // 2 + 1)
    q[:, 1::2] += order * solution.hoop[:, 2::2]
    q[:, 2::2] -= order * solution.hoop[:, 1::2]
    return q


def _static(lo, hi, a, m, order):
    """Coaxial static moments for constant and (1−2u) source variation."""
    # asinh(z/b) = sign(z) [log((|z| + R)/a) - log(2 sin(δ/2))].
    # Transform the last log exactly. Resolve variation in the first on
    # the scale |z|/a near δ=0, even for an axial interval much shorter than a.
    z, idx = np.unique(np.r_[lo, hi], return_inverse=True)
    scale = np.abs(z) / a
    edge = pi
    bounds = [pi]
    closest = np.min(scale[scale > 0], initial=pi)
    while edge > closest:
        edge /= 2
        bounds.append(edge)
    edges = np.asarray([0.0, *reversed(bounds)])
    x, w = _rule(order + m)
    delta = (edges[:-1, None] + np.diff(edges)[:, None] * x).ravel()
    weight = (np.diff(edges)[:, None] * w / pi).ravel()
    harmonics = np.arange(m + 1)
    cosines = weight[:, None] * np.cos(delta[:, None] * harmonics)
    b = 2 * np.sin(delta / 2)
    r = np.hypot(scale[:, None], b)
    smooth = np.log(scale[:, None] + r)
    result = smooth @ cosines
    result[:, 1:] += 0.5 / harmonics[1:]
    result *= np.sign(z)[:, None]
    left, right = idx.reshape(2, len(lo))
    coeff = result[right] - result[left]

    # For the mean mode, also integrate (1−2u)/R. With the signed midpoint
    # g/2, length h and t=h/(Rlo+Rhi), the angular integrand is
    # (g/h) [2 atanh(t)−2t]. Use the series on short, distant panels.
    g, h = hi + lo, hi - lo
    t = (h / a)[:, None] / (r[left] + r[right])
    linear = coeff[:, 0] - 2 * (t @ weight)
    short = h < abs(g) / 8
    x = t[short]
    series = np.polynomial.polynomial.polyval(x * x, 1 / np.arange(3, 18, 2))
    linear[short] = 2 * (x**3 * series) @ weight
    return coeff, linear * (g / h)


def _coaxial(lo, hi, a, k, m, order):
    """Fourier coefficients of the angle kernel integrated over axial ranges.

    Rows have one sign of z throughout. Return angular means against cos(mδ),
    plus the mean mode integrated against (1−2u). Both omit the common 1/(4π).
    """
    out, linear = (x.astype(complex) for x in _static(lo, hi, a, m, order))
    # Integrate expm1(-ikR)/R. Long panels split geometrically from the
    # closest endpoint. Grade the innermost interval and relative angle.
    left = np.minimum(abs(lo), abs(hi))
    right = np.maximum(abs(lo), abs(hi))
    start = left.copy()
    orientation = np.sign(hi + lo)
    x, w = _rule(order)
    y, v = _rule(3 * (order + m))
    angle = pi * y**3
    b = 2 * a * np.sin(angle / 2)
    cosines = (3 * v * y**2)[:, None] * np.cos(angle[:, None] * np.arange(m + 1))
    while len(active := np.flatnonzero(left < right)):
        low = left[active, None]
        high = np.minimum(right[active, None], np.maximum(a, 2 * low))
        u = np.where(low == 0, x**3, x)
        weight = np.where(low == 0, 3 * w * x**2, w) * (high - low)
        step = (high - low) * u
        z = low + step
        r = np.hypot(z[:, :, None], b)
        g = np.expm1(-1j * k * r) / r
        out[active] += np.einsum("ij,ijk->ik", weight, g) @ cosines
        rel = (low - start[active, None] + step) / (hi - lo)[active, None]
        shape = orientation[active, None] * (1 - 2 * rel)
        linear[active] += np.einsum("ij,ijk->ik", weight * shape, g) @ cosines[:, 0]
        left[active] = high[:, 0]
    return out, linear


def _basis(phi, m):
    modes = np.ones((len(phi), 2 * m + 1))
    angle = phi[:, None] * np.arange(1, m + 1)
    modes[:, 1::2], modes[:, 2::2] = np.cos(angle), np.sin(angle)
    return modes


def _panels(tube, rows, point):
    """Subdivide non-coaxial panels when the ring is close or phase varies fast."""
    start = np.zeros(len(rows))
    width = np.ones(len(rows))
    while len(rows):
        center = tube.frame(rows, start + width / 2)[0]
        distance = np.linalg.norm(center - point, axis=1)
        size = tube.length[rows] * width
        bound = distance - size / 2
        split = (size > 0.75 * distance) | (size * tube.k > 2) | (bound < 1.75 * tube.a)
        if np.any(distance < 1.75 * tube.a) or np.any(split & (size < 1e-6 * tube.a)):
            raise ValueError("remote panels too close to the ring")
        keep = ~split
        if keep.any():
            yield rows[keep], start[keep], width[keep], bound[keep]
        rows = np.repeat(rows[split], 2)
        width = np.repeat(width[split] / 2, 2)
        start = np.repeat(start[split], 2)
        start[1::2] += width[1::2]


def _remote(tube, rows, point, e1, e2, current, q, order, q1=None):
    """Direct torus quadrature on the pair of angles and Gaussian in source arclength."""
    m = len(current) // 2
    x, w = _rule(order)
    value = 0j
    for index, start, width, bound in _panels(tube, rows, point):
        for close in (True, False):
            select = (bound < 6 * tube.a) == close
            if not select.any():
                continue
            nphi = (2 if close else 1) * (order + m + 2)
            phi = (2 * pi / nphi) * np.arange(nphi)
            cosine, sine = tube.a * np.cos(phi), tube.a * np.sin(phi)
            modes = _basis(phi, m)
            ring = cosine[:, None] * e1 + sine[:, None] * e2
            test = modes @ current.conj() / nphi
            p = index[select]
            u = (start[select, None] + width[select, None] * x).ravel()
            weight = ((tube.length[p] * width[select])[:, None] * w).ravel()
            p = np.repeat(p, len(x))
            batch = max(1, 131072 // nphi**2)
            for i in range(0, len(p), batch):
                sl = slice(i, i + batch)
                c, _, f1, f2 = tube.frame(p[sl], u[sl])
                source = (
                    (c - point)[:, None, :]
                    + cosine[:, None] * f1[:, None, :]
                    + sine[:, None] * f2[:, None, :]
                )
                delta = source[:, None, :, :] - ring[None, :, None, :]
                r = np.sqrt(np.einsum("...i,...i->...", delta, delta))
                green = np.exp(-1j * tube.k * r) / r
                charge = (q[p[sl]] @ modes.T) / nphi
                if q1 is not None:
                    charge = charge + (q1[p[sl]] * (1 - 2 * u[sl]) / nphi)[:, None]
                value += weight[sl] @ np.einsum("ij,ij->i", test @ green, charge)
    return value


def _seam(tube, frames, j, current, q, order, q1=None, original=None):
    """Power of a ring oriented toward increasing s at the start of panel j."""
    center, tangent, e1, e2 = frames
    point = center[j]
    straight = np.all(tube.curvature == 0, axis=1)
    same = straight.copy()
    for vectors in (tangent, e1, e2):
        same &= np.linalg.norm(vectors - vectors[j], axis=1) < 1e-12
    z = (center - point) @ tangent[j]
    same &= np.linalg.norm(center - point - z[:, None] * tangent[j], axis=1) < 1e-12
    if not same[j - 1] or not same[j]:
        raise ValueError("a cut needs straight panels with matching frames")
    end = z + tube.length
    z[j - 1], end[j - 1] = -tube.length[j - 1], 0.0
    m = len(current) // 2
    coeff, linear = _coaxial(z[same], end[same], tube.a, tube.k, m, order)
    # Averages of the real modes squared are one for m=0 and 1/2 otherwise.
    weight = current.conj().copy()
    weight[1:] *= 0.5
    modes = (np.arange(2 * m + 1) + 1) // 2
    value = np.sum(coeff[:, modes] * q[same] * weight)
    if q1 is not None:
        value += weight[0] * (linear @ q1[same])
    rows = np.flatnonzero(~same)
    source = tube
    if original is not None:
        # Only the coaxial rule needs a panel edge at the ring. Integrate
        # the other sections directly over the unchanged physical current.
        parent, source, q, q1 = original
        rows = np.unique(parent[rows])
    value += _remote(source, rows, point, e1[j], e2[j], current, q, order, q1)
    return 0.5 * np.real(1j * ETA / (4 * pi * tube.k) * value)


def _records(solution, case, order, halves=None, *, source=None):
    """Yield the regional power and the three pairs of oriented face terms."""
    if order < 6:
        raise ValueError("use order >= 6")
    if case == "doublet":
        boxes = (("upper", 15.0, 4), ("drive", 1.0, 2))
        defaults = (0.3, 0.5, 0.7)
    elif case == "bend":
        boxes = (("bend", 0.0, 2),)
        defaults = (0.022, 0.06, 0.10)
    else:
        raise ValueError("case must be 'doublet' or 'bend'")
    halves = defaults if halves is None else tuple(halves)
    tube = solution.tube
    q = _divergence(solution)
    bubble = getattr(solution, "bubble", None)
    q1 = None
    mean = solution.axial[:, :, 0].mean(1)
    if bubble is not None:
        q1 = 4 * bubble / tube.length
        mean = mean + 2 / 3 * bubble
    original = None
    if source is not None:
        sol, parent = source
        original = (parent, sol.tube, _divergence(sol), 4 * sol.bubble / sol.tube.length)
    idx = np.arange(tube.n)
    frames = tube.frame(idx, np.zeros(tube.n))
    mid = tube.frame(idx, np.full(tube.n, 0.5))[0]
    power = 0.5 * np.real(tube.drive * mean.conj()) * tube.length
    for region, z, count in boxes:
        point = np.array([0.0, 0.0, z])
        for half in halves:
            inside = np.max(np.abs(mid - point), axis=1) < half
            signs = inside[:-1].astype(int) - inside[1:].astype(int)
            cuts = np.flatnonzero(signs) + 1
            if len(cuts) != count:
                raise ValueError("unexpected number of tube crossings")
            seam = 0.0
            oriented = np.zeros(3)
            for j in cuts:
                delta = np.abs(frames[0][j] - point)
                axis = np.argmax(delta)
                if abs(delta[axis] - half) > 1e-12 or abs(frames[1][j, axis]) < 1 - 1e-12:
                    raise ValueError("place panel boundaries at all box cuts, normal to the face")
                current = solution.axial[j, 0]
                if not np.allclose(current, solution.axial[j - 1, 1], rtol=1e-11, atol=1e-13):
                    raise ValueError("axial current must be continuous at a cut")
                term = signs[j - 1] * _seam(tube, frames, j, current, q, order, q1, original)
                seam += term
                oriented[axis] += term
            weak = 0.5 * solution.weak[inside].real.sum()
            yield Flux(region, half, power[inside].sum(), weak, seam), oriented


def regions(solution, case="doublet", *, order=12):
    """Power and discrepancy in W for cubes pierced at existing straight-panel ends."""
    return tuple(f for f, _ in _records(solution, case, order))
