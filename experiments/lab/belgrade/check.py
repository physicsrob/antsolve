"""Replay the blind comparison. Then bound two possible feed effects."""

from itertools import product
from math import hypot, isclose

from ..bench.passive import closest
from . import figure, model
from .compare import Interval, compare, span


def pieces(band):
    for i in range(100):
        delta = (band.high - band.low) / 100
        yield Interval(band.low + i * delta, band.high if i == 99 else band.low + (i + 1) * delta)


def maximum(first, second):
    """An upper bound on |u-v|/|u+conj(v)| over two admittance rectangles."""
    (a, b), (c, d) = first, second
    if min(a.low, c.low) <= 0:
        raise ValueError("positive real parts required")
    # Maximum imaginary difference. For fixed positive G1,G2 the ratio
    # increases with it. Enlarge the numerator and shrink the denominator.
    gap = max(abs(b.low - d.high), abs(b.high - d.low))
    return hypot(max(abs(a.low - c.high), abs(a.high - c.low)), gap) / hypot(a.low + c.low, gap)


def box(curve, band):
    return tuple(span(curve, c, band) for c in ("G", "B"))


def line(curve, point):
    """Lossless 50-ohm line of any length. No paired susceptance required."""
    reference = (Interval(20, 20), Interval(0, 0))
    rho = max(maximum(box(curve, sub), reference) for sub in pieces(point.band))
    if rho >= 1:
        raise ValueError("unbounded conductance")
    return 20 * (1 + rho) / (1 - rho)


def common(curves, readings):
    """Conditional on all four markers being at one frequency. No interpolation of ink."""
    group = {(p.name, p.component): p for p in readings}
    if len(readings) != 4 or set(group) != set(product(curves, "GB")):
        raise ValueError("one distinct set of four markers required")
    band = Interval(max(p.band.low for p in readings), min(p.band.high for p in readings))
    measured = [tuple(group[name, c].reading for c in "GB") for name in curves]
    # Rectangles here are disjoint. The general minimum would be zero
    # if both components overlapped.
    if all(a.low <= b.high and b.low <= a.high for a, b in zip(*measured)):
        lower = 0.0
    else:
        lower = closest(*measured)
    upper = max(maximum(*(box(curve, part) for curve in curves.values())) for part in pieces(band))
    return band, lower, upper


def investigate(curves, rows):
    tested = [p for p, _, _ in rows]
    largest = max((p for p in tested if p.name == "bare" and p.component == "G"), key=lambda p: p.y)
    limit = line(curves["bare"], largest)
    print(
        f"Bare peak symbol starts at {largest.reading.low:.2f} mS, 50 ohm line bound {limit:.4f} mS"
    )
    excluded = []
    for station in (450, 500, 550, 600):
        band, lower, upper = common(curves, [p for p in tested if abs(p.f - station) < 25])
        print(
            f"If measured together at {band.low:.1f} to {band.high:.1f} MHz,"
            f" minimum chart separation {lower:.6f}, maximum predicted bound {upper:.6f}"
        )
        if lower > upper:
            excluded.append(station)
    return limit, excluded


def main():
    curves = model.check()
    rows, zeros = compare(curves)
    if figure.draw(curves, rows, zeros) != (model.HERE / "sampling.svg").read_text(
        encoding="utf-8"
    ):
        raise ValueError("sampling plot differs from the calculations")
    limit, excluded = investigate(curves, rows)
    x, y, r = zeros["bare"]
    u, v, s = zeros["coated"]
    missed = {(p.name, p.component, p.f) for p, _, gap in rows if gap > 0}
    if len(rows) != 16 or missed != {
        ("bare", "G", 556.2),
        ("bare", "B", 597.9),
        ("coated", "G", 500.3),
        ("coated", "B", 547.7),
    }:
        raise ValueError("revisit individual marker comparisons")
    for value, expected in (
        (x - u, 18.453),
        (y - v, 19.302),
        (r.low - s.high, -6.164),
        (r.high - s.low, 43.031),
    ):
        if not isclose(value, expected, abs_tol=0.001):
            raise ValueError("revisit falling crossings")
    if limit >= 31.17 or excluded != [500, 550]:
        raise ValueError("revisit the feed checks")


if __name__ == "__main__":
    main()
