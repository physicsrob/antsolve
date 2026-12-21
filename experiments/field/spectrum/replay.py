"""Replay the point checks with only the Python standard library."""

import cmath
import csv
from pathlib import Path

DATA = Path(__file__).with_name("points.csv")
HEADER = ["case", "method", "propagating", "evanescent"] + [
    prefix + component for prefix in ("", "da_", "db_") for component in ("rr", "tt", "zz", "rz")
]


def _errors(x, y):
    for i in (0, 4, 8):
        ref = y[i : i + 4]
        yield max(abs(a - b) for a, b in zip(x[i : i + 4], ref)) / max(1e-7, *map(abs, ref))


def check(rows):
    data, counts = {}, {}
    for name, method, prop, evan, *raw in rows:
        value = tuple(map(complex, raw))
        methods = data.setdefault(name, {})
        if len(value) != 12 or not all(map(cmath.isfinite, value)) or method in methods:
            raise ValueError((name, method))
        methods[method] = value
        if method == "order10":
            counts[name] = (int(prop), int(evan))
    if len(data) != 15 or any(any(row) for row in data["air"].values()):
        raise ValueError("incomplete observations or matched reflection")
    failed = []
    print(
        "case         prop   evan   value      height     offset     refine     ref grid    order 6"
    )
    for name, cases in data.items():

        def compare(a, b):
            return tuple(_errors(cases[a], cases[b]))

        test = compare("order10", "ref36")
        fine = compare("order10", "order16")
        contour = compare("ref28", "ref36")
        coarse = compare("order6", "ref36")
        for i, bound in enumerate((1e-4, 3e-4, 3e-4)):
            if test[i] > bound or max(fine[i], contour[i]) > 0.5 * bound:
                failed.append((name, i))
        p, e = counts[name]
        print(
            f"{name:<11} {p:5} {e:6}",
            *(f"{x:.3g}".ljust(10) for x in (*test, max(fine), max(contour), max(coarse))),
        )
    if failed:
        raise ValueError(f"outside the frozen protocol {failed}")


if __name__ == "__main__":
    with DATA.open() as stream:
        reader = csv.reader(stream)
        if next(reader) != HEADER:
            raise ValueError("wrong point columns")
        check(reader)
