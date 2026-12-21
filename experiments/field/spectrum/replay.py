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


def first_attempt():
    """Show the initial near-air miss and both refinement errors."""
    with DATA.with_name("first.csv").open() as stream:
        reader = csv.reader(stream)
        if next(reader) != HEADER:
            raise ValueError("wrong initial point columns")
        data = {row[1]: tuple(map(complex, row[4:])) for row in reader}
    pairs = (("order10", "ref36"), ("order10", "order16"), ("ref28", "ref36"))
    errors = [next(_errors(data[a], data[b])) for a, b in pairs]
    print(
        "Initial near-air value, angular refinement, contour refinement",
        *(f"{e:.3g}" for e in errors),
    )
    if min(errors) < 1e-4:
        raise ValueError("initial near-air miss is missing")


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
    if len(data) != 16 or any(any(row) for row in data["air"].values()):
        raise ValueError("incomplete observations or matched reflection")
    failed = []
    print(
        "case         prop   evan   value      height     offset     refine     ref grid    order 6"
    )
    for name, cases in data.items():

        def compare(a, b):
            return tuple(_errors(cases[a], cases[b]))

        before, ref = ("ref112", "ref160") if name.startswith("near_") else ("ref28", "ref36")
        test = compare("order10", ref)
        fine = compare("order10", "order16")
        contour = compare(before, ref)
        coarse = compare("order6", ref)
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
    first_attempt()
    with DATA.open() as stream:
        reader = csv.reader(stream)
        if next(reader) != HEADER:
            raise ValueError("wrong point columns")
        check(reader)
