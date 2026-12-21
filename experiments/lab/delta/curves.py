"""Local cubic interpolation of complex impedance and finite x reading boxes."""

from bisect import bisect_right
import csv
from functools import lru_cache
from pathlib import Path

HERE = Path(__file__).resolve().parent
MHZ = 299.8 / 0.2032
RESOLUTION = 0.05  # mS, includes solver and central interpolation
CENTRE = (0.36, 0.51)


def read(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def admittance(row):
    return complex(float(row["G_mS"]), float(row["B_mS"]))


def tracks(folder):
    data = {}
    for part in ("base", "curves", "screen", "inch"):
        for row in read(folder / f"{part}.csv"):
            series = data.setdefault(row["case"], {})
            x = float(row["x"])
            if x in series or int(row["level"]) != 1:
                raise ValueError(f"duplicate prediction or wrong level in {row}")
            series[x] = admittance(row)
    return {name: Curve(points) for name, points in data.items()}


class Curve:
    """Y in mS, so the internal impedance representation uses kΩ."""

    def __init__(self, points):
        self.points = points
        self.x = tuple(sorted(points))
        if len(self.x) < 4:
            raise ValueError("need at least four samples")

    @lru_cache(maxsize=1024)
    def _cubic(self, i):
        # On [x_i,x_{i+1}], use the bracketing pair and one more
        # neighbour on each side where available.
        first = max(0, min(i - 1, len(self.x) - 4))
        nodes = self.x[first : first + 4]
        a = b = c = d = 0j
        for node in nodes:
            neighbours = [x for x in nodes if x != node]
            term = 1 / self.points[node]
            for other in neighbours:
                term /= node - other
            p, q, s = (self.x[i] - x for x in neighbours)
            a += term
            b += term * (p + q + s)
            c += term * (p * q + p * s + q * s)
            d += term * p * q * s
        return a, b, c, d

    def _cell(self, x):
        if x < self.x[0] or x > self.x[-1]:
            raise ValueError(f"outside grid at {x:g}")
        return min(len(self.x) - 2, bisect_right(self.x, x) - 1)

    def _local(self, x):
        i = self._cell(x)
        a, b, c, d = self._cubic(i)
        h = x - self.x[i]
        return ((a * h + b) * h + c) * h + d, (3 * a * h + 2 * b) * h + c, 3 * a * h + b, a

    def __call__(self, x):
        return 1 / self._local(x)[0]

    def slope(self, x):
        z, dz, _, _ = self._local(x)
        return -dz / z**2

    def crossing(self):
        signs = [
            (a, b)
            for a, b in zip(self.x, self.x[1:])
            if self.points[a].imag > 0 >= self.points[b].imag
        ]
        if len(signs) != 1:
            raise ValueError(f"need one downward crossing in {self.x}, got {signs}")
        lo, hi = signs[0]
        for _ in range(43):
            x = (lo + hi) / 2
            if self(x).imag > 0:
                lo = x
            else:
                hi = x
        return (lo + hi) / 2

    def peak(self):
        # Locate the sampled peak first, then maximize on both adjacent
        # intervals where the smooth resonance has a single maximum.
        i = max(range(len(self.x)), key=lambda i: self.points[self.x[i]].real)
        if i in (0, len(self.x) - 1):
            raise ValueError("peak not bracketed")
        lo, hi = self.x[i - 1], self.x[i + 1]
        for _ in range(60):
            p = lo + (hi - lo) / 3
            q = hi - (hi - lo) / 3
            if self(p).real < self(q).real:
                lo = p
            else:
                hi = q
        return (lo + hi) / 2

    def box(self, lo, hi, extra=RESOLUTION):
        """Bound both ordinates of the interpolant over the whole reading range."""
        if lo > hi:
            raise ValueError("inverted interval")
        nodes = [lo, *(x for x in self.x if lo < x < hi), hi]
        pad = 0.001  # mS, maximum secant remainder per accepted interval
        values = [self(lo)]

        def visit(left, right):
            mid = (left + right) / 2
            h = (right - left) / 2
            z, d, b, a = self._local(mid)
            # Triangle inequalities on the cubic Taylor expansion bound
            # |Z| from below and |Z'|, |Z''| from above throughout.
            floor = abs(z) - h * (abs(d) + h * (abs(b) + h * abs(a)))
            first = abs(d) + h * (2 * abs(b) + h * 3 * abs(a))
            second = 2 * abs(b) + 6 * h * abs(a)
            if floor > 0:
                curvature = 2 * first**2 / floor**3 + second / floor**2
                if curvature * h * h / 2 <= pad:
                    values.append(self(right))
                    return
            if h < 1e-12:
                raise ArithmeticError("cannot bound interpolated admittance")
            visit(left, mid)
            visit(mid, right)

        for left, right in zip(nodes, nodes[1:]):
            visit(left, right)
        return {
            part: (min(vals) - pad - extra, max(vals) + pad + extra)
            for part, vals in (
                ("G", [v.real for v in values]),
                ("B", [v.imag for v in values]),
            )
        }
