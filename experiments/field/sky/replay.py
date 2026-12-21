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


def panels(name, record, archive):
    """Four power measurements recover each full complex Hermitian form."""
    channels = ("sky", "prop", "evan")
    reference = [archive[name, "spectrum", key] for key in channels]
    work = spatial._work(archive["pec", "weak", "free"], archive[name, "spatial", "reflected"])
    coarse, fine = (
        [form(*row) for row in zip(*record[key], strict=True)] for key in ("base", "fine")
    )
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
        actual, reference = record[a], record[b]
        if not all(len(x) == 2 and all(len(row) == 3 for row in x) for x in (actual, reference)):
            raise ValueError("expected three powers and three slopes")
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
