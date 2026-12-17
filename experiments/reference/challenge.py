"""Post-development stress sample of familiar wire models, seed 20261216.

Dimensions are drawn in wavelengths before conversion to SI. Run the exact
same four numerical checks as the main corpus before interpreting outliers.
No parameter search, point rejection or rerolling.
"""

import argparse
import csv

import numpy as np

from ..tensor.compare import eval_case
from ..tensor.wire import C0, Plan
from .engine import run
from .models import RESULTS, ROOT, Model, Wire
from .probe import Probe

SEED = 20261216
FAMILIES = (
    "tilted_free",
    "stepped",
    "horizontal_pec",
    "sloped_soil",
    "loaded",
    "yagi",
    "rectangular_loop",
    "inverted_v",
    "phased",
    "t_vertical",
    "ek",
    "parallel",
)
LIMITS = dict(matrix_max_rel=1e-6, current_rel=1e-5, port_rel=1e-4, gain_max_db=0.01)


def generate(rng, family):
    f = 10 ** rng.uniform(np.log10(7), np.log10(500))
    scale = C0 / (f * 1e6)
    n = int(rng.choice([11, 15, 21, 25, 31]))
    length = rng.uniform(0.43, 0.58)
    radius = rng.uniform(0.0002, 0.0012)
    gap = rng.uniform(0.11, 0.35)
    height = rng.uniform(0.12, 1.5)
    az = rng.uniform(-np.pi, np.pi)
    tilt = rng.uniform(0, np.pi / 2)
    drive = ((1, n // 2 + 1, 1.0),)
    wires = []
    loads = ()
    ground = -1
    soil = (rng.uniform(4.0, 25.0), 10 ** rng.uniform(-3, -1))
    x, y, z = np.eye(3)
    hor = np.cos(az) * x + np.sin(az) * y

    def add(a, b, count=n, r=radius):
        wires.append(Wire(len(wires) + 1, count, tuple(a * scale), tuple(b * scale), r * scale))

    if family in ("tilted_free", "horizontal_pec", "sloped_soil", "ek", "loaded"):
        center = height * z + rng.uniform(-0.2, 0.2) * x
        axis = hor * np.cos(tilt) + z * np.sin(tilt)
        if family == "horizontal_pec":
            axis = hor
            ground = 1
        if family == "sloped_soil":
            center = center + z * length * np.sin(tilt) / 2
            ground = 0
        if family == "loaded":
            drive = ((1, n // 3, 1.0),)
            loads = (
                (
                    0,
                    1,
                    n // 2 + 1,
                    n // 2 + 1,
                    rng.uniform(0, 60),
                    rng.uniform(1e-9, 8e-8),
                    rng.uniform(5e-12, 2e-10),
                ),
            )
        r = rng.uniform(0.003, 0.012) if family == "ek" else radius
        add(center - axis * length / 2, center + axis * length / 2, r=r)
    elif family == "stepped":
        # Two outer pieces of distinct radius, and a single feed segment.
        h = length / (2 * n)
        add(-h * z, h * z, 1)
        add(-length * z / 2, -h * z, n // 2, radius * 0.8)
        add(h * z, length * z / 2, n // 2, radius * 1.2)
        drive = ((1, 1, 1.0),)
    elif family in ("phased", "parallel", "yagi"):
        add(-z * length / 2, z * length / 2)
        if family == "parallel":
            gap = rng.uniform(0.005, 0.05)
        other = rng.uniform(0.95, 1.1) * length
        add(gap * hor - other * z / 2, gap * hor + other * z / 2)
        if family == "phased":
            voltage = rng.uniform(0.1, 1.2) * np.exp(1j * rng.uniform(-np.pi, np.pi))
            drive = drive + ((2, n // 2 + 1, voltage),)
        if family == "yagi":
            d = gap + rng.uniform(0.1, 0.3)
            add(d * hor - z * 0.45 * length, d * hor + z * 0.45 * length)
            drive = ((2, n // 2 + 1, 1.0),)
    elif family == "rectangular_loop":
        a = hor * rng.uniform(0.15, 0.35)
        b = z * rng.uniform(0.12, 0.32)
        points = [x * 0, a, a + b, b]
        for start, end in zip(points, points[1:] + points[:1], strict=True):
            add(start, end, 11)
        drive = ((1, 6, 1.0),)
    elif family == "inverted_v":
        ground = 1
        high = height + length / 2
        for side in (-1, 1):
            add(z * high, z * height + side * hor * 0.42 * length, n // 2)
        drive = ((1, 1, 1.0),)
    elif family == "t_vertical":
        ground = 1
        top = length / 2 * z
        add(z * 0, top, 11)
        for side in (-1, 1):
            add(top, top + side * hor * 0.2 * length, 5)
        drive = ((1, 1, 1.0),)
    else:
        raise ValueError(family)
    return Model(tuple(wires), drive, f, ground, loads, family == "ek", soil)


def sample():
    rng = np.random.default_rng(SEED)
    for family in FAMILIES:
        for index in range(16):
            yield family, f"{family}_{index:02d}", generate(rng, family)


def test():
    probe = Probe()
    for family, name, job in sample():
        probe.start()
        ref, _ = run(probe.api, job)
        ref.update(probe.arrays())
        metrics = eval_case(Plan(job), ref, "legacy")
        del metrics["seconds"]
        metrics = {k: float(v) for k, v in metrics.items()}
        failed = " ".join(k for k, limit in LIMITS.items() if not metrics[k] <= limit)
        yield dict(
            name=name,
            family=family,
            n=job.n,
            gn=job.ground,
            frequency=job.f,
            passed=not failed,
            misses=failed,
            ref_R=ref["impedance"][0].real,
            ref_X=ref["impedance"][0].imag,
            **metrics,
        )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--decks", action="store_true", help="materialize fixed-column variants only")
    args = ap.parse_args()
    if args.decks:
        out = ROOT / ".build/challenge/fixed"
        out.mkdir(parents=True, exist_ok=True)
        for family, name, job in sample():
            (out / (name + ".nec")).write_text(job.deck(name, "fixed"))
    else:
        with open(RESULTS / "challenge.csv", "w") as f:
            for i, row in enumerate(test()):
                if not i:
                    w = csv.DictWriter(f, row.keys())
                    w.writeheader()
                w.writerow(row)
                f.flush()
                if not row["passed"]:
                    print(row, flush=True)
