"""Local tangential E on an undriven straight portion of a round PEC tube."""

from dataclasses import dataclass, replace
from functools import lru_cache
from math import hypot, pi, sqrt
from numbers import Integral

import numpy as np

from . import _round_contact, clearance, curved, fields, round, round_fields
from .types import ETA


@dataclass(frozen=True)
class PECResidual:
    """Surface RMS of peak phasors over the requested span, all in V/m.

    total combines axial and hoop in quadrature. The raw fields use the
    sampled rings alone. seam measures the RMS correction to the complex
    field from reconstructing both end profiles. Its phase matters when
    combining it with the raw fields. omitted is the sampled tangential
    field outside the angular current basis, already included in total.

    ring_change and angle_change are absolute changes in total on doubling
    one sample count with the other held fine. approach_change is the RMS
    complex difference between two exterior extrapolations. These measure
    sampling sensitivity on a fixed solution. They are not error bounds.
    """

    total_v_m: float
    axial_v_m: float
    hoop_v_m: float
    omitted_v_m: float
    raw_axial_v_m: float
    raw_hoop_v_m: float
    seam_v_m: float
    ring_change_v_m: float
    angle_change_v_m: float
    approach_change_v_m: float


def _span(solution, body, panels):
    if solution._pec_panels is None:
        raise ValueError("PEC residual requires boundary conditions from a prepared solve")
    if solution._earth is not None or solution._plane_wave is not None:
        raise ValueError("PEC residual requires a free-space transmitting solution")
    index = round._count(body, "body", 0, len(solution.currents) - 1)
    if index >= len(solution._pec_panels) or not solution._pec_panels[index]:
        raise ValueError("body must be a round perfect conductor")
    target = solution.currents[index]
    if target.jacket_radius is not None:
        raise ValueError("the exterior PEC residual requires a bare conductor")
    tube = target.surface
    if isinstance(panels, Integral):
        panels = (panels,)
    if (
        not isinstance(panels, (list, tuple, range, np.ndarray))
        or (isinstance(panels, np.ndarray) and panels.ndim != 1)
        or not 0 < len(panels) <= tube.panels
    ):
        raise ValueError("give one panel or a nonempty sequence of panel indices")
    n = tube.panels
    margin = 0 if tube.closed else 1
    ids = tuple(round._count(i, "interior panel", margin, n - 1 - margin) for i in panels)
    if any(i != (ids[0] + j) % n for j, i in enumerate(ids)):
        raise ValueError("panels must be consecutive and in path order")
    check = [(ids[0] - 1) % n, *ids, (ids[-1] + 1) % n]
    if not all(solution._pec_panels[index][i] for i in check) or tube.curvature[check].any():
        raise ValueError("panels and both neighbors must be straight and undriven")
    return target, ids


def _air(currents, index, ids):
    """Require a clear shell out to the outermost possible field sample."""
    tube = currents[index].surface
    start, end = ids[0], ids[-1]
    length = tube.length[list(ids)].sum()
    path = round.Path(tube.origin[start], tube.tangent[start])
    sleeve = path.line(length, 1).tube(1.02 * tube.a, m=0)
    # Adjoining pieces of a tangent sweep stay on their side of the
    # common end plane. Check the rest, including a possible return wire.
    piece = _round_contact._pieces(sleeve, 0)[0][0]
    scale = max(abs(tube.origin).max(), tube.a, tube.length.max())
    tol = 512 * np.finfo(float).eps * scale
    pieces = _round_contact._pieces(tube, 0)[0]
    left, right = tube.section[start] - 1, tube.section[end] + 1
    if tube.closed:
        left, right = left % len(pieces), right % len(pieces)
    adjacent = {left, *tube.section[list(ids)], right}
    for j, other in enumerate(pieces):
        if j in adjacent:
            continue
        if not _round_contact._clear(piece, other, tol):
            raise ValueError("insufficient air for an exterior approach to this span")
    for j, other in enumerate(currents):
        if j == index:
            continue
        offset = other.shift.detach().numpy()
        if isinstance(other.surface, round.RoundTube):
            from ._envelope import outer

            round.check_separation(sleeve, outer(other.surface, other.jacket_radius), offset)
        else:
            clearance.check_surface(sleeve, other.surface, offset, closed=other.m is not None)


@lru_cache(maxsize=32)
def _gauss(n):
    return curved._gauss(n)


@lru_cache(maxsize=32)
def _interpolation(n):
    """Lagrange interpolation from n Gauss rings onto a seam-graded rule."""
    # On each half-panel x = s^4 / 2. A 128-point rule integrates the
    # squared interpolant exactly through degree 31 (4*62 + 3 <= 255).
    s, b = _gauss(128)
    x, v = 0.5 * s**4, 2 * s**3 * b
    x = np.r_[x, 1 - x[::-1]]
    weight = np.sqrt(np.r_[v, v[::-1]])[:, None]
    u, w = _gauss(n)

    def basis(t):
        return np.polynomial.legendre.legvander(2 * t - 1, n - 1)

    # Discrete orthogonality at u gives the inverse without a linear solve.
    interpolate = basis(x) @ ((np.arange(1, 2 * n, 2)[:, None] * basis(u).T) * w)
    return x, weight, interpolate


@lru_cache(maxsize=64)
def _profiles(width, m, n):
    """Static end fields minus their own interpolants on the same rings.

    For distance t in radii and D² = t² + 4 sin²(phi/2), each axial
    profile is the integral of cos(j phi)/D. The hoop field needs its
    primitive. The derivative of log((1+D/t)/2) is 1/D - 1/t, with the
    last term integrating to zero in every nonconstant angular order.
    """
    x, _, interpolate = _interpolation(n)
    u, _ = _gauss(n)
    t = width * np.r_[x, u][:, None]
    # Stretch angle to resolve the rapid variation near phi = 0.
    y, b = _gauss(96)
    q = np.arcsinh(pi / t)
    phi = t * np.sinh(q * y)
    w = b * t * q * np.cosh(q * y)
    d = np.hypot(t, 2 * np.sin(phi / 2))

    def defect(kernel):
        profile = np.column_stack([(kernel * np.cos(j * phi)).sum(1) for j in range(m + 1)])
        return (profile[:-n] - interpolate @ profile[-n:])[:, (np.arange(2 * m + 1) + 1) // 2]

    return defect(w / d), defect(w * np.log((1 + d / t) / 2))


@lru_cache(maxsize=32)
def _angular(m, angles):
    """Angular basis and its azimuthal derivative at uniform angles."""
    j = np.arange(1, m + 1)[:, None]
    phi = j * (2 * pi * np.arange(angles) / angles)
    c, s = np.cos(phi), np.sin(phi)
    basis = np.ones((2 * m + 1, angles))
    derivative = np.zeros_like(basis)
    basis[1::2], basis[2::2] = c, s
    derivative[1::2], derivative[2::2] = -j * s, j * c
    return basis, derivative


def _log_amplitudes(target, k, ids):
    """Axial field coefficient at each bounding cut from the jump of div J."""
    tube = target.surface
    p = 2 * tube.m + 1
    _, charge = round.triplets(tube, k)
    values = round_fields._map(charge, tube.panels * (p + 1), target.j)
    q = values.detach().numpy().reshape(-1, p + 1)
    cuts = np.array([*ids, (ids[-1] + 1) % tube.panels])
    jump = q[cuts, :p] - q[cuts - 1, :p]
    # The last column multiplies 1 - 2u, in the mean only.
    jump[:, 0] += q[cuts, -1] + q[cuts - 1, -1]
    return (-1j * ETA / (4 * pi**2 * tube.a)) * jump


def _trace(currents, k, tube, i, u, angles):
    """Two quadratic extrapolations from four positive radial distances."""
    center, tangent, e1, e2 = tube.frame(i, u)
    phi = 2 * pi * np.arange(angles) / angles
    c, s = np.cos(phi)[:, None], np.sin(phi)[:, None]
    radial = c * e1[:, None] + s * e2[:, None]
    hoop = c * e2[:, None] - s * e1[:, None]
    # Stay near the surface relative to both the radius and the nearest
    # seam. Never evaluate on a cut or on the metal itself.
    edge = tube.length[i] * np.minimum(u, 1 - u)
    h = 0.0025 * np.minimum(edge, min(tube.a, 1 / k))
    if h.min() <= 256 * np.finfo(float).eps * max(abs(center).max(), tube.a, tube.length[i]):
        raise ValueError("unresolved approach distances, use local coordinates")
    radius = tube.a + np.array([1, 2, 4, 8])[:, None] * h
    points = center[:, None] + radius[:, :, None, None] * radial
    e, _ = fields.near(currents, k, points.reshape(-1, 3))
    e = e.numpy().reshape(points.shape)
    projected = np.stack(((e * tangent[:, None]).sum(-1), (e * hoop).sum(-1)), axis=-1)
    fine = (8 * projected[0] - 6 * projected[1] + projected[2]) / 3
    coarse = (8 * projected[1] - 6 * projected[2] + projected[3]) / 3
    return fine, fine - coarse


def _norm(x):
    return float(np.hypot.reduce(np.abs(x).ravel(), initial=0.0))


def _sample(trace, amplitude, tube, i):
    """Interpolate only the remainder after removing the two end profiles."""
    n, angles = trace.shape[:2]
    _, weight, interpolate = _interpolation(n)
    axial, hoop = _profiles(tube.length[i] / tube.a, tube.m, n)
    basis, derivative = _angular(tube.m, angles)
    left, right = amplitude
    # The axial singularity is even in distance to a cut. Its primitive
    # is odd. Each defect already subtracts the sampled profile, so this
    # retains cross terms with the rest of the complex field.
    da = (axial * left + axial[::-1] * right) @ basis
    dh = (hoop * left - hoop[::-1] * right) @ derivative
    a, h = trace[:, :, 0], trace[:, :, 1]
    raw = np.sqrt(_gauss(n)[1] / angles)[:, None]
    w = weight / sqrt(angles)
    return np.array(
        (
            _norm(w * (interpolate @ a + da)),
            _norm(w * (interpolate @ h + dh)),
            _norm(raw * a),
            _norm(raw * h),
            hypot(_norm(w * da), _norm(w * dh)),
        )
    )


def pec_residual(solution, panels, *, body, rings, angles):
    """Evaluate a fixed solution in coordinates relative to the observed body."""
    target, ids = _span(solution, body, panels)
    tube = target.surface
    rings = round._count(rings, "rings", 2, 16)
    minimum = 2 * tube.m + 2
    angles = max(6, minimum) if angles is None else round._count(angles, "angles", minimum, 128)
    currents = tuple(replace(c, shift=c.shift - target.shift) for c in solution._sources)
    _air(currents, body, ids)
    amplitudes = _log_amplitudes(target, solution.k, ids)
    u, w = _gauss(2 * rings)
    positions = np.r_[u, _gauss(rings)[0]]
    length = tube.length[list(ids)].sum()
    # Accumulate weighted norms across unequal panels. Use absolute units
    # throughout so a null never appears in a denominator.
    components = np.zeros(5)
    omitted = approach = by_ring = by_angle = 0.0
    for j, i in enumerate(ids):
        scale = sqrt(tube.length[i] / length)
        traces, delta = _trace(currents, solution.k, tube, i, positions, 2 * angles)
        fine, sparse = traces[: len(u)], traces[len(u) :]
        amp = amplitudes[j : j + 2]
        components = np.hypot(components, scale * _sample(fine, amp, tube, i))
        by_ring = hypot(by_ring, scale * hypot(*_sample(sparse, amp, tube, i)[:2]))
        by_angle = hypot(by_angle, scale * hypot(*_sample(fine[:, ::2], amp, tube, i)[:2]))
        # Parseval on both complex components. Positive and negative orders
        # through m are represented. The rest are aliased samples of the tail.
        spectrum = np.fft.fft(fine, axis=1, norm="forward")
        tail = spectrum[:, tube.m + 1 : 2 * angles - tube.m]
        weight = np.sqrt(w)[:, None, None]
        omitted = hypot(omitted, scale * _norm(tail * weight))
        approach = hypot(approach, scale * _norm(delta[: len(u)] * weight) / sqrt(2 * angles))
    axial, hoop, raw_axial, raw_hoop, seam = components.tolist()
    total = hypot(axial, hoop)
    if not np.isfinite((*components, total, omitted, approach, by_ring, by_angle)).all():
        raise ArithmeticError("nonfinite PEC residual")
    return PECResidual(
        total_v_m=total,
        axial_v_m=axial,
        hoop_v_m=hoop,
        omitted_v_m=omitted,
        raw_axial_v_m=raw_axial,
        raw_hoop_v_m=raw_hoop,
        seam_v_m=seam,
        ring_change_v_m=abs(total - by_ring),
        angle_change_v_m=abs(total - by_angle),
        approach_change_v_m=approach,
    )
