"""Compare fixed launch geometries and observed single-ordinate plot marks."""

from math import pi, sqrt, tan
from pathlib import Path
import sys

from ..delta.check import write
from ..delta.compare import compact, metrics, outside, readings
from ..delta.curves import CENTRE, MHZ
from .curves import HERE, tracks

FIXTURE = HERE.parent / "fixture"


def table(curves):
    base = curves["continuation"].crossing()
    for name, c in curves.items():
        x = c.crossing()
        yield dict(
            case=name,
            x=x,
            MHz=x * MHZ,
            shift_MHz=(x - base) * MHZ,
            G_zero_mS=c(x).real,
            G_040_mS=c(0.4).real,
            B_040_mS=c(0.4).imag,
            G_046_mS=c(0.46).real,
            B_046_mS=c(0.46).imag,
        )


def marks(plot, curves):
    for source, observations in readings(FIXTURE / (plot + ".csv")).items():
        for part, x, y, dx, dy in observations:
            if not CENTRE[0] <= x - dx <= x + dx <= CENTRE[1]:
                continue
            row = dict(plot=plot, source=source, component=part, x=x, read_mS=y, dx=dx, dy_mS=dy)
            for case, c in curves.items():
                v = c(x)
                row[case] = (v.real if part == "G" else v.imag) - y
                row[case + "_miss"] = outside(y, dy, c.box(x - dx, x + dx)[part])
            yield row


def _mul(first, second):
    v = [x * y for x in first for y in second]
    return min(v), max(v)


def bound(c, r, y0, lo, hi, n=24):
    """Enclose all B after moving the reference plane over a half-interval.

    Use t=tan(beta d). Each region has fixed signs of B,t and |t|<1.
    Split only to reduce dependency overestimation of interval arithmetic.
    """
    u = r["x"] - r["dx"]
    du = 2 * r["dx"] / n
    dl = (hi - lo) / n
    k = 2 * pi * sqrt(2.3) / 203.2
    result = []
    for i in range(n):
        x0, x1 = u + i * du, u + (i + 1) * du
        coords = c.box(x0, x1)
        g, b = coords["G"], coords["B"]
        if not (g[0] > 0 and b[1] < 0):
            raise ValueError("expected positive conductance and negative susceptance")
        offset = (y0 * y0 - g[1] ** 2 - b[0] ** 2, y0 * y0 - g[0] ** 2 - b[1] ** 2)
        for j in range(n):
            t = tuple(tan(k * v) for v in _mul((x0, x1), (lo + j * dl, lo + (j + 1) * dl)))
            if not -1 < t[0] <= t[1] < 1 or t[0] * t[1] < 0:
                raise ValueError("unexpected electrical length interval")
            t2 = sorted([t[0] ** 2, t[1] ** 2])
            angular = _mul(b, (1 - t2[1], 1 - t2[0]))
            product = _mul(offset, t)
            numerator = tuple(y0 * (y0 * d + v) for d, v in zip(angular, product, strict=True))
            bt = _mul(b, t)
            if y0 - bt[1] <= 0:
                raise ValueError("invalid denominator bound")
            denom = ((y0 - bt[1]) ** 2 + g[0] ** 2 * t2[0], (y0 - bt[0]) ** 2 + g[1] ** 2 * t2[1])
            result.extend(_mul(numerator, (1 / denom[1], 1 / denom[0])))
    return min(result), max(result)


def delay_bounds(plot, rows, c, y0):
    b = sorted((r for r in rows if r["component"] == "B"), key=lambda r: r["x"])
    near = min(b, key=lambda r: abs(r["read_mS"]))
    for marker, lo, hi in ((near, 0.0, 12.7), (b[-2], -12.7, 0.0)):
        limits = bound(c, marker, y0, lo, hi)
        yield dict(
            plot=plot,
            lo_mm=lo,
            hi_mm=hi,
            x=marker["x"],
            dx=marker["dx"],
            read_B_mS=marker["read_mS"],
            dy_mS=marker["dy_mS"],
            B_min_mS=limits[0],
            B_max_mS=limits[1],
            miss_mS=outside(marker["read_mS"], marker["dy_mS"], limits),
        )


def report(folder):
    from ..delta.curves import read

    curves = tracks(folder)
    residuals, scores, planes = [], [], []
    z = {r["case"]: float(r["z0"]) for r in read(folder / "screen.csv")}
    for plot in ("burke", "miller_burke", "jiao", "trace"):
        rows = list(marks(plot, curves))
        residuals.extend(rows)
        scores.extend(metrics(rows, name) for name in curves)
        if plot != "trace":
            name = "continuation" if plot == "jiao" else "inch"
            planes.extend(delay_bounds(plot, rows, curves[name], 500 / z[name]))
    return dict(
        crossings=compact(list(table(curves))),
        ordinates=compact(residuals),
        scores=compact(scores),
        planes=compact(planes),
    )


if __name__ == "__main__":
    folder = Path(sys.argv[1]) if len(sys.argv) > 1 else HERE
    for name, rows in report(folder).items():
        write(folder / (name + ".csv"), rows)
