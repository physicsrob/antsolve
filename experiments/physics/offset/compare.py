"""Apply the targets from protocol.md to two separately generated predictions."""

from argparse import ArgumentParser
import csv
from io import StringIO
from math import hypot, isfinite
from pathlib import Path

from ..joint.evidence import read, number

HERE = Path(__file__).resolve().parent
LIMITS = {"Z": 1.0, "F": 2.0, "dZ": 3.0, "dF": 3.0}


def observations(path):
    rows = read(path)
    result = {}
    controls = []
    for row in rows:
        tag = row["case"]
        if not tag or tag in result:
            raise ValueError(f"missing or duplicate case {tag!r} in {path}")
        z, p, q, dz, dp, dq = (number(row, k) for k in ("Z", "P", "Q", "dZ", "dP", "dQ"))
        if not all(isfinite(abs(x)) for x in (z, p, q, dz, dp, dq)):
            raise ValueError(f"nonfinite prediction in {tag}")
        result[tag] = {"Z": (z,), "F": (p, q), "dZ": (dz,), "dF": (dp, dq)}
        if row["last"] == "1" and tag != "prediction":
            controls.append(tag)
        elif row["last"] != "0":
            raise ValueError("mark only the last refinement steps with last=1")
        pin = float(row["feed_W"])
        if not (pin > 0 and abs(pin / (0.5 / z).real - 1) < 1e-6 and float(row["radiated_W"]) > 0):
            raise ValueError(f"check the 1 V drive and radiated power for {tag}")
    if len(controls) < 2:
        raise ValueError("include at least plate and wire refinement controls")
    return result["prediction"], {tag: result[tag] for tag in controls}


def norm(x):
    return hypot(*(abs(v) for v in x))


def compare(line, tube):
    trial, line_steps = line
    ref, tube_steps = tube
    for name, limit in LIMITS.items():
        scale = norm(ref[name])
        if scale == 0:
            raise ValueError(f"relative comparison undefined for {name}")

        def error(a, b):
            return 100 * norm(x - y for x, y in zip(a[name], b[name], strict=True)) / scale

        def changes(values, rows):
            return max((error(values, sample), tag) for tag, sample in rows.items())

        cross = error(trial, ref)
        dl, lcase = changes(trial, line_steps)
        dt, tcase = changes(ref, tube_steps)
        if max(dl, dt) > limit:
            status = "unresolved"
        else:
            status = "agree" if cross < limit else "disagree"
        yield dict(
            quantity=name,
            limit_pct=limit,
            method_difference_pct=cross,
            max_line_change_pct=dl,
            line_control=lcase,
            max_tube_change_pct=dt,
            tube_control=tcase,
            decision=status,
        )


def report():
    line, tube = (
        observations(HERE.parent / ("offset_" + tag) / "results.csv") for tag in ("line", "tube")
    )
    rows = list(compare(line, tube))
    out = StringIO()
    wr = csv.DictWriter(out, rows[0].keys(), lineterminator="\n")
    wr.writeheader()
    for row in rows:
        wr.writerow({k: round(v, 8) if isinstance(v, float) else v for k, v in row.items()})
    return out.getvalue()


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    rows = report()
    print(rows, end="")
    target = HERE / "comparison.csv"
    if args.write:
        target.write_text(rows)
    elif target.read_text() != rows:
        raise AssertionError("the offset comparison changed")
