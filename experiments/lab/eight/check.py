"""Compare the two plots directly with the unadjusted inch geometry. Standard library."""

import argparse
from math import isfinite

from ..delta.check import MHZ, RESOLUTION, admittance, read, tracks, write
from ..delta.compare import compact, horizontal_scales, outside, readings
from ..delta.curves import Curve, HERE as DATA
from .measure import HERE, PLOT, plan


def measured():
    return readings(PLOT)["measurement"]


def predictions(path):
    points = {}
    outer = {}
    fine = []
    power = []
    for row, (role, x, level) in zip(read(path), plan(), strict=True):
        if (row["role"], float(row["x"]), int(row["level"]), row["case"]) != (
            role,
            x,
            level,
            "inch",
        ):
            raise ValueError("prediction belongs to a different case")
        y = admittance(row)
        if not (
            abs(float(row["MHz"]) - x * MHZ) < 1e-9
            and 0 <= float(row["residual"]) < 1e-4
            and isfinite(abs(y))
            and y.real > 0
            and abs(2 * float(row["accepted_mW"]) - y.real) < 1e-10
            and float(row["heat_mW"]) == 0
        ):
            raise ValueError(f"invalid solution at {x}")
        if role == "outer":
            outer[x] = y
            continue
        power.append(abs(2 * float(row["radiated_mW"]) / y.real - 1))
        if role == "symbol":
            points[x] = y
        else:
            fine.append(abs(points[x] - y))

    curves = tracks(DATA)
    central = curves["inch"]
    whole = Curve({**outer, **central.points})
    interpolation = [abs(whole(x) - val) for x, val in points.items()]
    for label, values, limit in (
        ("interpolation, mS", interpolation, RESOLUTION),
        ("mesh, mS", fine, RESOLUTION),
        ("relative power imbalance", power, 0.001),
    ):
        print(f"Max {label} ({len(values)}) = {max(values):.6g}")
        if not all(0 <= v < limit for v in values):
            raise ArithmeticError(label)
    return curves, whole, points


def compare(whole, points):
    rows = []
    for part, x, y, dx, dy in measured():
        bounds = whole.box(x - dx, x + dx)[part]
        model = points[x].real if part == "G" else points[x].imag
        if not bounds[0] <= model <= bounds[1]:
            raise ArithmeticError("direct solve outside curve enclosure")
        rows.append(
            dict(
                plot="peters_richmond",
                component=part,
                x=x,
                dx=dx,
                read_mS=y,
                dy_mS=dy,
                direct_mS=model,
                error_mS=model - y,
                low_mS=bounds[0],
                high_mS=bounds[1],
                miss_mS=outside(y, dy, bounds),
            )
        )
    return rows


def audit(path):
    curves, whole, points = predictions(path)
    rows = compare(whole, points)
    if len(rows) != 40:
        raise ValueError("incomplete figure transcription")
    for part in ("G", "B"):
        group = [r for r in rows if r["component"] == part]
        misses = [r for r in group if r["miss_mS"] > 0]
        print(f"{part} misses {len(misses)} of {len(group)}")
        for row in sorted(misses, key=lambda r: -r["miss_mS"])[:4]:
            print(
                f"  {row['x']:.5f}   model {row['direct_mS']:+6.3f}    "
                f"ink {row['read_mS']:+6.3f}    miss {row['miss_mS']:.3f} mS"
            )

    # The nearest B zero and the first two symbols after x=0.45
    # are the same landmarks as in the other editions.
    near = [r for r in rows if 0.40 < r["x"] < 0.49]
    shifted = list(horizontal_scales(near, curves))
    if len(shifted) != 14 or not all(r["miss_mS"] > 0 for r in shifted):
        raise ArithmeticError("revisit uniform scaling")
    for r in shifted:
        if r["case"] == "inch":
            print(f"Scaled {r['test_x']:.5f}    remaining miss {r['miss_mS']:.3f} mS")
    return {"ordinates": compact(rows), "scale": compact(shifted)}


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    for name, output in audit(HERE / "predictions.csv").items():
        path = HERE / (name + ".csv")
        if args.write:
            write(path, output)
        elif read(path) != output:
            raise ValueError(f"outdated table {path}")
