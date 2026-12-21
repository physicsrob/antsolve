"""Check saved sky and transmission data using only Python's standard library."""

import json
import math
from pathlib import Path

from ...assembly.ground import replay as spatial

DATA = Path(__file__).with_name("evidence.json")


def require(error, limit, label):
    if not 0 <= error <= limit:
        raise ValueError(f"{label} error {error:g} exceeds {limit:g}")


def form(a, b, together, quadrature):
    cross = complex(together - a - b, a + b - quadrature) / 2
    return a, cross, cross.conjugate(), b


def norm(a, b=4 * (0,)):
    """Largest absolute eigenvalue of the difference of two Hermitian forms."""
    x, y, _, z = (u - v for u, v in zip(a, b, strict=True))
    return abs(x + z) / 2 + math.hypot(abs(x - z) / 2, abs(y))


def measures(raw):
    if len(raw) != 2 or any(len(row) != 3 or not all(map(math.isfinite, row)) for row in raw):
        raise ValueError("expected three finite powers and three slopes")
    return raw


def panels(name, record, archive):
    """Four power measurements recover each full complex Hermitian form."""
    channels = ("sky", "prop", "evan")
    reference = [archive[name, "spectrum", key] for key in channels]
    work = spatial._work(archive["pec", "weak", "free"], archive[name, "spatial", "reflected"])

    def recover(key):
        values, slopes = zip(*(measures(row) for row in record[key]), strict=True)
        return ([form(*row) for row in zip(*columns, strict=True)] for columns in (values, slopes))

    coarse, coarse_slope = recover("base")
    fine, slope = recover("fine")
    reference_slope = spatial._work(4 * (0,), archive[name, "spatial", "slope"])
    scale = max(1e-6, norm(reference_slope))
    error = norm(spatial._sum(*slope), reference_slope) / scale
    refined = norm(spatial._sum(*slope), spatial._sum(*coarse_slope)) / scale
    print(
        name,
        "height, refinement, through-plane propagating slope",
        *(f"{x:.5g}" for x in (error, refined, norm(slope[1]))),
    )
    require(error, 0.03, name + " height")
    require(refined, 0.015, name + " height refinement")
    require(norm(slope[1]), 3e-8, name + " transmitted propagating slope")
    flux_error, change = [], []
    for a, b, c in zip(coarse, fine, reference, strict=True):
        if not spatial._minimum(b) >= -1e-9:
            raise ValueError(f"negative flux over {name}")
        flux_error.append(spatial.quotients(b, c)[0])
        change.append(spatial.quotients(a, b)[0])
    total = spatial._sum(*fine)
    balance, weak = spatial.quotients(total, work)
    shift = spatial.quotients(spatial._sum(*coarse), total)[0]
    no_cross = spatial.quotients((total[0], 0, 0, total[3]), work)[0]
    no_evan = spatial.quotients(spatial._sum(*fine[:2]), work)[0]
    print(
        name,
        "flux, change, balance, weak, total change, no cross, no evanescent",
        *(
            f"{x:.5g}"
            for x in (max(flux_error), max(change), balance, weak, shift, no_cross, no_evan)
        ),
    )
    require(max(flux_error), 0.01, name + " flux")
    require(max(change), 0.005, name + " flux refinement")
    require(max(balance, weak), 0.001, name + " balance")
    require(shift, 0.0005, name + " balance refinement")
    if name in ("soil", "sea") and min(no_cross, no_evan) <= 0.001:
        raise ValueError(f"undetected negative control over {name}")


def vertical(name, record):
    def difference(a, b):
        actual, reference = measures(record[a]), measures(record[b])
        return [
            max(abs(x - y) / max(1e-6, abs(y)) for x, y in zip(row, target, strict=True))
            for row, target in zip(actual, reference, strict=True)
        ]

    errors = difference("fine", "reference")
    coarse = difference("base", "fine")
    controls = difference("reference_base", "reference")
    print(
        name,
        "power, slope, grid changes, reference changes",
        *(f"{x:.5g}" for x in (*errors, *coarse, *controls)),
    )
    for error, change, control, limit in zip(errors, coarse, controls, (0.01, 0.03), strict=True):
        require(error, limit, name + " vertical")
        require(max(change, control), limit / 2, name + " vertical refinement")
    watts, slopes = record["fine"]
    if min(watts) <= 0 or slopes[2] >= 0 or not all(map(math.isfinite, watts + slopes)):
        raise ValueError("nonphysical power or height slope")


def check(data):
    archive = spatial.read()
    for name in ("air", "pec", "soil", "sea"):
        panels(name, data["panels"][name], archive)
    for name in ("soil", "sea", "lossless"):
        vertical(name, data["vertical"][name])


if __name__ == "__main__":
    check(json.loads(DATA.read_text()))
