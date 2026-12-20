"""Locate and probe the first spurious resonance. Write only on request."""

from argparse import ArgumentParser
import csv
from pathlib import Path

from .sphere import Problem, cavity, locate, observe


def study():
    for n, variant in ((2, "base"), (3, "base"), (4, "base"), (3, "quadrature"), (3, "inscribed")):
        opt = dict(order=10, cutoff=1.65, match=variant != "inscribed")
        if variant == "quadrature":
            opt.update(order=14, cutoff=2.2)
        peak, width = locate(n, **opt)
        if not 0 < width < 1e-4:
            raise ArithmeticError("out of range width")
        print(n, variant, "peak", peak.body.k, "width", width, flush=True)
        points = {"peak": peak.body.k}
        if variant == "base":
            points.update(analytic=cavity(), guide=2.744, control=2.9)
            if n == 3:
                points.update({f"offset{i:+d}": peak.body.k + i * width for i in [-25, -1, 1, 25]})
        for name, x in points.items():
            p = peak if name == "peak" else Problem.build(x, n, **opt)
            methods = [0, 1]
            if name in ("peak", "control"):
                methods.extend(["magnetic", "combined", "weak"])
                if n == 3 and variant == "base":
                    methods += [0.1, 10]
            for weight in methods:
                row = observe(
                    p, weight, order=14 if variant == "quadrature" else 12, check=name == "peak"
                )
                if name == "peak" and variant == "base":
                    print(
                        weight,
                        "center",
                        row["center"],
                        "cond",
                        row["cond1_est"],
                        "back",
                        row["back_error"],
                        "power",
                        row["optical_rel"],
                        flush=True,
                    )
                yield dict(
                    triangles=20 * n * n, variant=variant, sample=name, ka=x, width=width, **row
                )


def record(rows):
    table = Path(__file__).with_name("sphere.csv")
    with table.open("w", newline="") as f:
        writer = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow(
                {k: format(v, ".15g") if isinstance(v, float) else v for k, v in row.items()}
            )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = list(study())
    if args.write:
        record(rows)
