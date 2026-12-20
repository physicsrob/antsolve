"""Check the archived complex matrices with the Python standard library."""

import cmath
import csv
import math
from pathlib import Path

EVIDENCE = Path(__file__).with_name("evidence.csv")
FLOOR = 1e-6  # watts at unit peak-current norm


def write(data):
    with EVIDENCE.open("w", newline="") as stream:
        rows = csv.writer(stream, lineterminator="\n")
        rows.writerow(["case", "method", "quantity", "11", "12", "21", "22"])
        for key, matrix in data.items():
            values = [str(complex(x)).strip("()") for x in matrix]
            rows.writerow([*key, *values, *([""] * (4 - len(values)))])


def read():
    data = {}
    with EVIDENCE.open() as stream:
        rows = csv.reader(stream)
        next(rows)
        for case, method, quantity, *values in rows:
            key = (case, method, quantity)
            if key in data or len(values) != 4 or (case == "wire" and any(values[1:])):
                raise ValueError(key)
            data[key] = tuple(map(complex, values[:1] if case == "wire" else values))
    return data


def _limit(value, bound, label):
    if not value <= bound:
        raise ValueError(f"{label} is {value:.6g}, above {bound:.6g}")
    return value


def _error(a, b, floor):
    return max(abs(x - y) / max(abs(y), floor) for x, y in zip(a, b, strict=True))


def _sum(*forms):
    return tuple(map(sum, zip(*forms, strict=True)))


def _hermitian(form):
    """Return the independent entries of the Hermitian part of a 2 × 2 matrix."""
    a, b, c, d = form
    return a.real, (b + c.conjugate()) / 2, d.real


def _work(free, reflected):
    if len(free) == 1:
        return ((free[0] + reflected[0]).real / 2,)
    a, b, d = _hermitian(_sum(free, reflected))
    return a / 2, b / 2, b.conjugate() / 2, d / 2


def _minimum(form):
    if len(form) == 1:
        _limit(abs(form[0].imag), 1e-12, "imaginary power")
        return form[0].real
    a, b, d = _hermitian(form)
    _limit(_error(form, (a, b, b.conjugate(), d), 1), 1e-12, "non-Hermitian power")
    return (a + d) / 2 - math.hypot((a - d) / 2, abs(b))


def quotients(actual, reference):
    """Maximum relative discrepancy over all drives and error on the weakest one.

    Rotate the difference E into the reference eigenspace. Its determinant
    gives the squared off-diagonal modulus. Divide rows and columns by
    square roots of the floored reference eigenvalues and take spectral radius.
    """
    error = tuple(a - b for a, b in zip(actual, reference, strict=True))
    if len(error) == 1:
        return (abs(error[0]) / max(reference[0].real, FLOOR),) * 2
    a, b, d = _hermitian(reference)
    x, y, z = _hermitian(error)
    lo = _minimum(reference)
    hi = a + d - lo
    if hi == lo:
        largest = max(abs(_minimum(error)), abs(x + z - _minimum(error)))
        return (largest / max(lo, FLOOR),) * 2
    # Project onto the smaller eigenvalue using (hi I - reference)/(hi - lo).
    e = ((hi - a) * x + (hi - d) * z - 2 * (b.conjugate() * y).real) / (hi - lo)
    f = x + z - e
    cross2 = max(0, e * f - x * z + abs(y) ** 2)
    lo, hi = max(lo, FLOOR), max(hi, FLOOR)
    p, q = e / lo, f / hi
    radius = abs((p + q) / 2) + math.hypot((p - q) / 2, math.sqrt(cross2 / (lo * hi)))
    return radius, abs(p)


def check(data):
    for key, matrix in data.items():
        if len(matrix) != (1 if key[0] == "wire" else 4) or not all(map(cmath.isfinite, matrix)):
            raise ValueError(key)

    dropped, truncated = [], []
    print(
        "case  Z error   slope     refine Z  refine dh  min W     balance   weak mode  no cross   no evan"
    )
    for case in ("air", "pec", "soil", "sea", "wire"):

        def get(method, name):
            return data[case, method, name]

        def compare(first, second):
            return tuple(
                _error(get(first, q), get(second, q), floor)
                for q, floor in (("reflected", 0.01), ("slope", 0.1))
            )

        primary = "cartesian" if case == "wire" else "spatial"
        limits = {"air": (0, 0), "pec": (1e-4, 1e-4)}.get(case, (0.005, 0.01))
        comparisons = [(primary, "spectrum")]
        if case == "wire":
            changes = [("cartesian_base", "cartesian"), ("spectrum_base", "spectrum")]
        else:
            changes = [
                ("spatial_base", "spatial_radial"),
                ("spatial_radial", "spatial"),
                ("spectrum_base", "spectrum_grid"),
                ("spectrum_grid", "spectrum"),
            ]
        if case == "pec":
            comparisons.extend([(primary, "weak"), ("spectrum", "weak")])
            changes.append(("weak_base", "weak"))
        for method in {item for pair in comparisons + changes for item in pair}:
            for name, floor in (("reflected", 0.01), ("slope", 0.1)):
                value = get(method, name)
                if case == "air" and any(value):
                    raise ValueError("matched reflection")
                if case != "wire":
                    _limit(
                        abs(value[1] - value[2]) / max(abs(value[1]), floor), 1e-7, "reciprocity"
                    )

        def maxima(pairs):
            return [max(column) for column in zip(*(compare(*pair) for pair in pairs))]

        errors, refinement = maxima(comparisons), maxima(changes)
        step = _error(get("spectrum", "coarse_slope"), get("spectrum", "slope"), 0.1)
        refinement[1] = max(refinement[1], step)
        for error, change, bound in zip(errors, refinement, limits):
            _limit(error, bound, case + " comparison")
            _limit(change, bound / 2, case + " refinement")

        def work(method, base=False):
            free = "cartesian" if case == "wire" else "weak"
            free_case = "wire" if case == "wire" else "pec"
            r = data[free_case, free + ("_base" if base else ""), "free"]
            return _work(r, get(method, "reflected"))

        accepted = work(primary)
        _limit(-_minimum(accepted), 1e-9, case + " passive work")
        for first, second in changes:
            base = work(first, first.endswith("_base"))
            _limit(quotients(base, work(second))[0], 0.0005, case + " work refinement")
        sky, prop, evan = (get("spectrum", key) for key in ("sky", "prop", "evan"))
        for key, flux in zip(("sky", "prop", "evan"), (sky, prop, evan)):
            _limit(-_minimum(flux), 1e-9, case + " passive " + key)
            previous = get("spectrum_base", key)
            if case != "wire":
                grid = get("spectrum_grid", key)
                _limit(quotients(previous, grid)[0], 0.005, case + " grid refinement")
                previous = grid
            _limit(quotients(previous, flux)[0], 0.005, case + " flux refinement")
            if case == "wire":
                ref = get("cartesian", key)
                _limit(
                    quotients(get("cartesian_base", key), ref)[0], 0.005, key + " wire refinement"
                )
                _limit(quotients(flux, ref)[0], 0.01, key + " wire")
        outgoing = _sum(sky, prop, evan)
        balance, weak = quotients(outgoing, accepted)
        _limit(balance, 0.001, case + " balance")
        _limit(weak, 0.001, case + " weakest mode")
        diagonal = (outgoing[0], 0, 0, outgoing[3]) if case != "wire" else outgoing
        no_cross = quotients(diagonal, accepted)[0]
        no_evan = quotients(_sum(sky, prop), accepted)[0]
        if case in ("soil", "sea"):
            dropped.append(no_cross)
            truncated.append(no_evan)
        info = (*errors, *refinement, _minimum(accepted), balance, weak, no_cross, no_evan)
        print(f"{case:<5}", *(f"{x:.3g}".ljust(9) for x in info))
    if min(max(dropped), max(truncated)) <= 0.001:
        raise ValueError("negative control failed to discriminate")


if __name__ == "__main__":
    check(read())
