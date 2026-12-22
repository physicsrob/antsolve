"""Independent mesh replay using the physical routes and one low-level Plan per frequency."""

import cmath
from dataclasses import dataclass
from itertools import pairwise
import math
from numbers import Integral

from antsolve import Model, Wire
from antsolve.kernels import Plan


@dataclass(frozen=True)
class Measurements:
    """Complex impedance, linear power gain and average input power in frequency order."""

    impedance_ohm: tuple[complex, ...]
    gain: tuple[float, ...]
    accepted_power_w: tuple[float, ...]


def _count(n):
    if isinstance(n, bool) or not isinstance(n, Integral) or n < 1:
        raise ValueError("expected a positive integer for each count")
    return int(n)


def _vertices(a, b, n, shifted, shorten=None):
    """Retain both joints and move only the requested interior boundaries."""
    if shorten and n < 2:
        raise ValueError("a local move needs at least two segments on the end leg")
    yield a
    for j in range(1, n):
        offset = 0.2 * math.sin(math.tau * j / n) if shifted else 0.0
        if shorten == "start" and j == 1:
            offset = -0.5
        elif shorten == "end" and j == n - 1:
            offset = 0.5
        t = (j + offset) / n
        yield tuple(p + t * (q - p) for p, q in zip(a, b, strict=True))
    yield b


def _xyz(point):
    return float(point.x), float(point.y), float(point.z)


def _local_ends(routes, source, move):
    """Find the target leg and orientation on each directly attached wire."""
    ends = {}
    for terminal in (source.minus, source.plus):
        hits = [
            (name, i)
            for name, route in routes.items()
            for i, point in enumerate(route.points)
            if point is terminal
        ]
        if len(hits) != 1:
            raise ValueError("each terminal must belong to exactly one attached route")
        name, index = hits[0]
        last = len(routes[name].points) - 1
        if not last or name in ends or index not in (0, last):
            raise ValueError("local moves require terminals at the ends of distinct routes")
        if move == "far":
            index = last - index
        ends[name] = (0, "start") if index == 0 else (last - 1, "end")
    return ends


def _spans(routes, source, counts, factor, parts, shifted, move=None):
    if routes.keys() != counts.keys():
        raise ValueError("expected counts for each physical route")
    if move not in (None, "near", "far") or (shifted and move is not None):
        raise ValueError("choose the shifted mesh or one local move ('near' or 'far')")
    ends = _local_ends(routes, source, move) if move else {}
    radius = source.radius
    if radius is None:
        radii = {
            float(w.radius)
            for w in routes.values()
            if source.minus in w.points or source.plus in w.points
        }
        if len(radii) != 1:
            raise ValueError("ambiguous drive radius")
        radius = radii.pop()

    # Drive first. Use one Wire per ordinary segment in every replay, so
    # changing the positions of the cuts preserves tags and source indices.
    yield Wire(1, parts, _xyz(source.minus), _xyz(source.plus), float(radius))
    for tag, (name, route) in enumerate(routes.items(), 2):
        target, side = ends.get(name, (None, None))
        legs = zip(pairwise(route.points), counts[name], strict=True)
        for i, ((a, b), n) in enumerate(legs):
            shorten = side if i == target else None
            cuts = _vertices(_xyz(a), _xyz(b), _count(n) * factor, shifted, shorten)
            for start, end in pairwise(cuts):
                yield Wire(tag, 1, start, end, float(route.radius))


def _measure(model, peak_v, azimuth, elevation):
    plan = Plan(model)
    geometry = plan.geometry()
    abc = plan.solve(geometry)[-1]
    currents = (abc[0] + abc[2])[plan.feeds].tolist()
    # Sum real powers of the individual sources before forming a port current.
    accepted = 0.5 * math.fsum(
        (v * i.conjugate()).real for (_, _, v), i in zip(model.sources, currents, strict=True)
    )
    if not math.isfinite(accepted) or accepted <= 0:
        raise ArithmeticError("expected finite positive input power")
    impedance = peak_v / (sum(currents) / len(currents))

    scale = plan.profile.radians_per_degree
    et, ep = plan.field(geometry, abc, (90 - elevation) * scale, azimuth * scale)
    field_squared = abs(et.item()) ** 2 + abs(ep.item()) ** 2
    gain = plan.profile.two_pi * field_squared / (plan.profile.eta * accepted)
    if not cmath.isfinite(impedance) or not math.isfinite(gain):
        raise ArithmeticError("nonfinite mesh replay")
    return impedance, gain, accepted


def rebuild(
    problem, x, factor: int, parts: int, *, shifted: bool = False, move: str | None = None
) -> Measurements:
    """Rebuild a study Problem from its physical definition and ordinary count multiplier.

    Keep the active span uniform in all cases, with the peak voltage shared
    equally across exactly parts segments. The dipole uses broadside gain.
    A local move halves the passive segment touching each terminal ('near')
    or at the opposite end of each attached wire ('far').
    """
    factor, parts = _count(factor), _count(parts)
    routes, source = problem.layout(*x)
    wires = tuple(_spans(routes, source, problem.counts, factor, parts, shifted, move))
    peak = complex(source.peak_v)
    sources = tuple((1, j, peak / parts) for j in range(1, parts + 1))
    options = {}
    if problem.ground is not None:
        soil = problem.ground
        options = dict(ground=0, soil=(soil.epsilon_r, soil.conductivity_s_per_m))

    hz = problem.frequency_hz
    frequencies = hz if isinstance(hz, tuple) else (hz,)
    direction = problem.direction or (0.0, 0.0)
    rows = []
    for frequency in frequencies:
        model = Model(wires, sources, frequency / 1e6, ge=0, **options)
        rows.append(_measure(model, peak, *direction))
    return Measurements(*zip(*rows, strict=True))
