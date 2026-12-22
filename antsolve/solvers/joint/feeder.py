"""Read metal currents across a parallel pair and estimate a line reflection.

Distances are in metres and currents in peak amperes with exp(+j omega t).
Both ring integrals point along the same chosen direction in space,
regardless of the order in which the tubes were drawn.
"""

from dataclasses import dataclass
from math import hypot
from numbers import Integral

import numpy as np
import torch

from .mesh import coordinates
from .round import RoundTube, current
from .types import _shape, _tensor


@dataclass(frozen=True, eq=False)
class PairCurrents:
    """Signed currents at corresponding planes on two conductors."""

    first: torch.Tensor
    second: torch.Tensor

    @property
    def common(self):
        """Current per wire flowing in the same direction on both."""
        return (self.first + self.second) / 2

    @property
    def differential(self):
        """Current flowing forward on the first wire and back on the second."""
        return (self.first - self.second) / 2


def _span(solution, leg, axis):
    if not (
        isinstance(leg, (list, tuple))
        and len(leg) == 2
        and all(isinstance(i, Integral) and not isinstance(i, bool) and i >= 0 for i in leg)
        and leg[0] < len(solution.currents)
    ):
        raise ValueError("each leg requires a (body, section) index pair")
    body, section = leg
    tube = solution.currents[body].surface
    if not isinstance(tube, RoundTube):
        raise TypeError("select a RoundTube on each leg")
    if section > tube.section[-1]:
        raise ValueError("no such tube section")
    i = np.searchsorted(tube.section, section)
    sign = 1 if tube.tangent[i] @ axis > 0 else -1
    # Include consecutive collinear sections even if they use different grading.
    along = np.linalg.norm(tube.tangent - sign * axis, axis=1) < 1e-12
    valid = along & ~tube.curvature.any(axis=1)
    if not valid[i]:
        raise ValueError("select straight tube sections parallel to direction")
    start = np.flatnonzero(~valid[:i]).max(initial=-1) + 1
    end = i + np.flatnonzero(~valid[i:]).min(initial=tube.panels - i)
    return body, start, end, sign


def _read(solution, span, axis, positions):
    b, start, end, sign = span
    body = solution.currents[b]
    t = body.surface
    starts = sign * (t.origin[start:end] @ axis)
    shift = body.shift @ torch.from_numpy(axis)
    s = sign * (torch.from_numpy(positions.copy()) - shift)
    # Translate the cuts with respect to the tube. The panel choice is
    # discrete, but the location inside that panel must retain its gradient.
    values = s.detach().numpy()
    ix = np.searchsorted(starts, values, side="right").clip(1, len(starts)) - 1
    panels = start + ix
    distance = s - torch.from_numpy(starts[ix])
    lengths = torch.from_numpy(t.length[panels])
    scale = max(abs(positions).max(), abs(starts).max(), lengths.max().item())
    tol = 128 * np.finfo(float).eps * scale
    if tol >= lengths.min():
        raise ValueError("unresolved panel position. Use smaller world coordinates")
    if (distance < -tol).any() or (distance > lengths + tol).any():
        raise ValueError("a sampling plane is outside the selected straight span")
    f = (distance / lengths).clamp(0, 1)
    # The net current is exactly quadratic inside a panel. Query the
    # existing fixed-fraction ring integral at three Lagrange nodes.
    left, mid, right = current(body, panels, np.array([[0.0], [0.5], [1.0]]))
    return sign * ((1 - f) * left + f * right + 4 * f * (1 - f) * (mid - (left + right) / 2))


def _positions(positions_m):
    x = coordinates(positions_m, name="positions_m")
    if x.ndim != 1 or not x.size:
        raise ValueError("positions_m requires a nonempty vector of plane coordinates")
    return x


def _pair(solution, first, second, direction):
    axis = coordinates(direction, name="direction")
    if axis.shape != (3,) or not 0 < hypot(*axis) < np.inf:
        raise ValueError("direction requires a nonzero Cartesian vector")
    axis = axis / hypot(*axis)
    a, b = (_span(solution, leg, axis) for leg in (first, second))
    if a == b:
        raise ValueError("choose two distinct straight runs")
    return axis, a, b


def pair_currents(solution, first, second, positions_m, *, direction):
    """Sample two parallel straight spans of an Antsolve surface solution.

    Select each leg by (body, section), both zero based. Each line or arc
    in TubePath counts once. A straight section identifies the entire
    straight run between bends. Legs may belong to the same tube.

    Each cut satisfies dot(point, unit(direction)) = position_m in world
    coordinates. Both currents are positive along direction. On jacketed
    tubes only metal current enters the result. Derivatives through shifts
    use the local panel, so avoid cuts exactly at seams when differentiating
    an axial displacement. Sampling planes and direction are fixed.
    """
    axis, a, b = _pair(solution, first, second, direction)
    places = _positions(positions_m)
    return PairCurrents(*(_read(solution, leg, axis, places) for leg in (a, b)))


@dataclass(frozen=True, eq=False)
class PairRMS:
    """Spatial RMS of peak phasors in amperes over a fixed interval."""

    common: torch.Tensor
    differential: torch.Tensor


def pair_current_rms(solution, first, second, interval_m, *, direction):
    """Integrate both modal current magnitudes over the same stretch of line.

    Give two increasing coordinates using the convention of pair_currents.
    Split at every panel seam of either wire. The squared magnitude of
    the sum or difference is quartic at most on each piece, so a three
    point Gauss rule is exact for the represented currents. Moving a
    seam adds no boundary term to the first derivative since the ring
    currents are continuous. Keep the physical integration limits fixed.
    """
    axis, a, b = _pair(solution, first, second, direction)
    bounds = _positions(interval_m)
    if len(bounds) != 2 or bounds[0] >= bounds[1]:
        raise ValueError("interval_m requires two increasing plane coordinates")
    cuts = [bounds]
    for index, start, end, _ in (a, b):
        body = solution.currents[index]
        tube = body.surface
        last = tube.origin[end - 1] + tube.length[end - 1] * tube.tangent[end - 1]
        seams = np.vstack((tube.origin[start:end], last)) @ axis
        seams += (body.shift @ torch.from_numpy(axis)).item()
        cuts.append(seams[(seams > bounds[0]) & (seams < bounds[1])])
    edges = np.unique(np.concatenate(cuts))
    nodes, weights = np.polynomial.legendre.leggauss(3)
    half = np.diff(edges) / 2
    positions = edges[:-1, None] + half[:, None] * (1 + nodes)
    w = torch.from_numpy((half[:, None] * weights / (bounds[1] - bounds[0])).ravel()).sqrt()
    pair = PairCurrents(*(_read(solution, leg, axis, positions.ravel()) for leg in (a, b)))
    return PairRMS((w * pair.common).norm(), (w * pair.differential).norm())


@dataclass(frozen=True, eq=False)
class CurrentWaves:
    """Fitted incident and reflected *current* amplitudes at the requested plane."""

    incident: torch.Tensor
    reflected: torch.Tensor
    relative_residual: torch.Tensor
    condition: float

    @property
    def reflection(self):
        """Voltage reflection coefficient assuming one uniform line mode."""
        return -self.reflected / self.incident


def fit_current_waves(positions_m, current_a, *, beta, plane_m, attenuation=0.0):
    """Fit traveling waves to samples of a current such as PairCurrents.differential.

    Positive current and the incident wave both point along increasing
    position. Fit A exp(-g x) + B exp(+g x), with x = position - plane_m
    and g = attenuation + j beta in Np/m and rad/m. Give fixed real line
    parameters. No line impedance or wave speed is inferred from the geometry.

    Report the relative 2-norm residual and the design matrix condition
    number. Compare fits over different windows before interpreting -B/A.
    A junction, nearby body or a second propagating mode can spoil this
    representation even on an accurately solved assembly.
    """
    positions = _positions(positions_m)
    if len(np.unique(positions)) < 3 or _shape(current_a, "current_a") != positions.shape:
        raise ValueError("supply matching vectors with at least three distinct positions")
    line = coordinates([beta, plane_m, attenuation], name="wave parameters")
    if line.shape != (3,) or line[0] <= 0 or line[2] < 0:
        raise ValueError("expected positive beta, scalar plane_m and nonnegative attenuation")
    signal = _tensor(current_a, "current_a")
    scale = signal.abs().max().detach()
    if not torch.isfinite(scale) or not scale > 0:
        raise ValueError("current samples must be finite and not all zero")
    with np.errstate(over="ignore", invalid="ignore"):
        gx = (line[2] + 1j * line[0]) * (positions - line[1])
        basis = np.exp(np.column_stack((-gx, gx)))
    if not np.isfinite(basis).all():
        raise ValueError("unresolved wave phase or attenuation")
    # Decompose only the fixed two-column geometry. Keep the samples and
    # fit in PyTorch, including derivatives of complex current amplitudes.
    u, s, vh = np.linalg.svd(basis, full_matrices=False)
    floor = np.sqrt(np.finfo(float).eps)
    if s[1] <= floor * s[0]:
        raise ValueError("sampling planes cannot separate the two waves")
    normalized = signal / scale
    amplitudes = torch.from_numpy((vh.conj().T / s) @ u.conj().T) @ normalized
    incident, reflected = amplitudes
    # Off-model currents can be nearly orthogonal to both waves. A
    # comparison against the reflected wave alone would then pass noise.
    peak = abs(basis[:, 0]).max()
    physical = amplitudes * scale
    if (
        not torch.isfinite(physical).all()
        or physical[0] == 0
        or abs(incident) <= floor * abs(reflected)
        or abs(incident) * peak <= floor
    ):
        raise ValueError("incident current wave is unresolved")
    error = (torch.from_numpy(basis) @ amplitudes - normalized).norm() / normalized.norm()
    return CurrentWaves(*physical, error, float(s[0] / s[1]))
