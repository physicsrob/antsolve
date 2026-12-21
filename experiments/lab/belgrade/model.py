"""Replay the aperture sweep. Interpolate complex impedance across 5 MHz intervals."""

import csv
from math import isclose, isfinite, log, pi, sqrt
from pathlib import Path

HERE = Path(__file__).parent
GRID = range(405, 626, 5)
FINE = (405, 475, 525, 575, 625, 452.5, 502.5, 552.5, 602.5)
Z0 = 376.73 * log(6.9 / 3) / (2 * pi)


def segment(z, step, t):
    return 1000 / (z + t * step)


def turning(z, step, component):
    """Stationary parameters for Re or Im of 1/(z+t*step)."""
    # Write the requested component as (a+b*t)/(c+d*t+e*t*t).
    # Its derivative vanishes when e*b*t²+2*e*a*t+a*d-b*c=0.
    a, b = (z.real, step.real) if component == "G" else (-z.imag, -step.imag)
    c, d, e = abs(z) ** 2, 2 * (z.conjugate() * step).real, abs(step) ** 2
    if e:
        if b == 0:
            yield -d / (2 * e)
        else:
            discriminant = (a * e) ** 2 - b * e * (a * d - b * c)
            if discriminant >= 0:
                for sign in (-1, 1):
                    yield (-a * e + sign * sqrt(discriminant)) / (b * e)


class Sweep:
    def __init__(self, values):
        if tuple(values) != tuple(GRID):
            raise ValueError("wrong frequency grid")
        self.z = {f: 1000 / value for f, value in values.items()}

    def knots(self, low, high, component):
        """All extrema within a closed frequency interval, including its ends."""
        if not (GRID[0] <= low <= high <= GRID[-1] and component in ("G", "B")):
            raise ValueError((low, high, component))
        for a, b in zip(GRID, GRID[1:]):
            if low > b or high < a:
                continue
            z, step = self.z[a], self.z[b] - self.z[a]
            left = (max(low, a) - a) / (b - a)
            right = (min(high, b) - a) / (b - a)
            for t in (left, right, *turning(z, step, component)):
                if left <= t <= right:
                    yield (a + t * (b - a), segment(z, step, t))

    def __call__(self, f):
        return next(self.knots(f, f, "G"))[1]

    def zero(self):
        for a, b in zip(GRID, GRID[1:]):
            x, y = self.z[a].imag, self.z[b].imag
            if x < 0 <= y:
                return a - (b - a) * x / (y - x)
        raise ValueError("missing falling B zero")

    def peak(self):
        f, y = max(self.knots(GRID[0], GRID[-1], "G"), key=lambda item: item[1].real)
        return f, y.real


def check(path=HERE / "predictions.csv"):
    """Validate both grids, the incident wave, power and fine-mesh checks."""
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 110:
        raise ValueError("incomplete sweep")
    results = {}
    for name in ("bare", "coated"):
        values = {1: {}, 2: {}}
        sizes = {1: set(), 2: set()}
        error = 0
        for row in rows:
            if row["case"] != name:
                continue
            level = int(row["level"])
            f = float(row["MHz"])
            y = complex(float(row["G_mS"]), float(row["B_mS"]))
            accepted, radiated = float(row["accepted_W"]), float(row["radiated_W"])
            gamma = (1000 - Z0 * y) / (1000 + Z0 * y)
            if not (
                f not in values[level]
                and isfinite(abs(y))
                and y.real > 0
                and min(accepted, radiated) > 0
                and isfinite(radiated)
                and isclose(accepted, (1 - abs(gamma) ** 2) / (2 * Z0), rel_tol=1e-10)
                and 0 <= float(row["residual"]) < 1e-6
            ):
                raise ValueError(row)
            error = max(error, abs(1 - radiated / accepted))
            sizes[level].add(int(row["unknowns"]))
            values[level][f] = y
        model = Sweep(values[1])
        if not (
            tuple(values[2])[:-1] == FINE
            and isclose(next(reversed(values[2])), model.zero(), rel_tol=0, abs_tol=1e-9)
            and sizes[1] == {18480}
            and sizes[2] == {40380}
        ):
            raise ValueError((name, sizes, values[2]))
        diff = max(abs(model(f) - v) for f, v in values[2].items())
        print(
            f"{name} zero {model.zero():.6f} MHz, peak G {model.peak()}, power {error:.4%}, max change {diff:.6f} mS"
        )
        if error >= 0.001 or diff > 0.05:
            raise ValueError("numerical control exceeded target")
        results[name] = model
    return results


if __name__ == "__main__":
    check()
