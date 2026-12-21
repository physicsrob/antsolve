"""Read every symbol at its own coordinates, then repeat the same sparse sampling."""

import csv
from dataclasses import dataclass
from itertools import product

from . import model, trace

ALLOWANCE = 0.05


@dataclass(frozen=True)
class Interval:
    low: float
    high: float

    def __post_init__(self):
        if not self.low <= self.high:
            raise ValueError("empty interval")

    def __sub__(self, other):
        return Interval(self.low - other.high, self.high - other.low)

    def ends(self):
        return self.low, self.high


def enclosing(values, extra=0):
    items = list(values)
    return Interval(min(items) - extra, max(items) + extra)


def project(value, component):
    if component not in ("G", "B"):
        raise ValueError(component)
    return value.real if component == "G" else value.imag


def span(curve, component, band):
    return enclosing(
        (project(y, component) for _, y in curve.knots(*band.ends(), component)), ALLOWANCE
    )


@dataclass(frozen=True)
class Point:
    name: str
    component: str
    f: float
    band: Interval
    y: float
    reading: Interval
    clear: bool


def points():
    path = model.HERE / "readings.csv"
    if path.read_bytes() != trace.render():
        raise ValueError("trace and readings disagree")
    with path.open(newline="") as f:
        for r in csv.DictReader(f):
            yield Point(
                r["condition"],
                r["component"],
                float(r["f_MHz"]),
                Interval(float(r["f_lo_MHz"]), float(r["f_hi_MHz"])),
                float(r["Y_mS"]),
                Interval(float(r["Y_lo_mS"]), float(r["Y_hi_mS"])),
                r["quality"] == "clear",
            )


def secant(x1, x2, y1, y2):
    if not (x1 < x2 and y1 > 0 > y2):
        raise ValueError("positive and negative susceptances needed")
    return x1 + (x2 - x1) * y1 / (y1 - y2)


def zero(curve, observed):
    a, b = next((a, b) for a, b in zip(observed, observed[1:]) if a.y > 0 > b.y)
    # Positive left ordinate, negative right. The secant root is monotone
    # in both abscissas and both ordinates, so endpoints suffice.
    interval = enclosing(
        secant(*entry)
        for entry in product(*(s.ends() for s in (a.band, b.band, a.reading, b.reading)))
    )
    center = secant(a.f, b.f, a.y, b.y)
    matched = secant(a.f, b.f, curve(a.f).imag, curve(b.f).imag)
    return center, matched, interval


def compare(curves):
    symbols = list(points())
    rows = []
    for point in symbols:
        if point.band.high < model.GRID[0] or point.band.low > model.GRID[-1]:
            continue
        if not point.clear or point.band.low < model.GRID[0] or point.band.high > model.GRID[-1]:
            print(point.name, point.component, point.f, "partial" if point.clear else "ambiguous")
            continue
        curve = curves[point.name]
        band = span(curve, point.component, point.band)
        miss = max(0, point.reading.low - band.high, band.low - point.reading.high)
        central = project(curve(point.f), point.component)
        rows.append((point, band, miss))
        print(
            f"{point.name} {point.component} {point.f:.1f} MHz {point.y:.2f} vs {central:.3f} mS,"
            f" model [{band.low:.3f},{band.high:.3f}], gap {miss:.4f} mS"
        )
    print(len(symbols) - len(rows), "symbols outside full coverage")
    zeros = {}
    for name, curve in curves.items():
        kept = [p for p, _, _ in rows if p.name == name]
        peak = max((p for p in kept if p.component == "G"), key=lambda p: p.y)
        center, matched, interval = zeros[name] = zero(
            curve, [p for p in kept if p.component == "B"]
        )
        error = (matched - center) / center
        print(
            f"{name} first B zero from measured symbols {center:.3f} MHz"
            f" [{interval.low:.3f},{interval.high:.3f}], sampled model {matched:.3f}, error {error:+.3%}"
        )
        print(f"Largest G marker {peak.y:.3f} mS at {peak.f} MHz, model {curve(peak.f).real:.3f}")
    (x, y, r), (u, v, s) = zeros["bare"], zeros["coated"]
    limits = r - s
    thick = curves["bare"].zero() - curves["coated"].zero()
    print(
        f"Drop in MHz. Measured secants {x - u:.3f} [{limits.low:.3f},{limits.high:.3f}],"
        f" matched {y - v:.3f}, dense {thick:.3f}, matched error {y - v - x + u:+.3f}"
    )
    print("Full comparisons", len(rows), " misses ", sum(m > 0 for _, _, m in rows))
    return rows, zeros
