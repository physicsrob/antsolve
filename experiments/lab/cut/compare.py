"""Compare new complex reflection data with a prediction for each exposure."""

import argparse
from math import isfinite
from pathlib import Path

from ..delta.curves import read
from .model import CONTROL, FREQUENCIES, TIP, reflection

HERE = Path(__file__).parent
KEYS = {(f, t) for f in FREQUENCIES for t in TIP}


def scattering(row):
    z = complex(float(row["s11_re"]), float(row["s11_im"]))
    if not isfinite(abs(z)):
        raise ValueError("nonfinite reflection")
    return z


def measurements(path):
    samples = {}
    for row in read(path):
        key = float(row["MHz"]), float(row["tip_mm"])
        if not all(map(isfinite, key)):
            raise ValueError("bad frequency or exposure")
        if key in KEYS:
            if key in samples:
                raise ValueError(f"duplicate measurement {key}")
            samples[key] = scattering(row)
    if set(samples) != KEYS:
        raise ValueError(f"missing measurements {sorted(KEYS - set(samples))}")
    return samples


def predicted():
    rows = read(HERE / "predictions.csv")
    expected = {(f, t, "disk", 1) for f, t in KEYS} | {(635, t, "disk", 2) for t in TIP}
    expected |= {(635, t, k, 1) for t in CONTROL for k in ("image", "coax")}
    records = {}
    imbalance = []
    for row in rows:
        key = int(row["MHz"]), int(row["tip_mm"]), row["case"], int(row["level"])
        z = scattering(row)
        y = 0.001 * complex(float(row["G_mS"]), float(row["B_mS"]))
        if not (
            key in expected
            and key not in records
            and 0 <= float(row["residual"]) < 1e-4
            and abs(z - reflection(y)) < 1e-12
            and abs(z) < 1
            and float(row["accepted"]) > 0
        ):
            raise ArithmeticError(f"invalid simulated result {key}")
        records[key] = z
        imbalance.append(abs(float(row["radiated"]) / float(row["accepted"]) - 1))
    if set(records) != expected or not all(v < 0.003 for v in imbalance):
        raise ArithmeticError("missing controls or excessive power imbalance")
    print(f"{len(rows)} solves. Maximum fractional power discrepancy {max(imbalance):.4g}")
    for name, tips, a, b in (
        ("mesh", TIP, ("disk", 1), ("disk", 2)),
        ("image", CONTROL, ("image", 1), ("coax", 1)),
    ):
        largest = max(abs(records[(635, t, *a)] - records[(635, t, *b)]) for t in tips)
        print(f"635 MHz {name} control, maximum change in reflection {largest:.4g}")
        if largest >= 0.002:
            raise ArithmeticError(name)
    return {(f, t): records[f, t, "disk", 1] for f, t in KEYS}


def ratio(points, f, tip, radius):
    """Send reflections at 0, 12 and 72 mm to 0, 1 and infinity."""
    if not (isfinite(radius) and 0 <= radius < 1):
        raise ValueError("reading radius must lie in [0,1)")
    a, b, c, d = (points[f, t] for t in (0, 12, 72, tip))
    e = 2 * radius
    if min(abs(a - b), abs(a - c), abs(b - c)) <= e:
        raise ValueError("reference states are unresolved")

    def product(x, y):
        return x * y, e * (abs(x) + abs(y) + e)

    n, dn = product(d - a, b - c)
    den, dd = product(d - c, b - a)
    if abs(den) <= dd:
        raise ValueError("unresolved denominator for cross ratio")
    h = n / den
    return h, (dn + abs(h) * dd) / (abs(den) - dd)


def analyze(points, model, radius):
    print("MHz    |ΔS11| maximum    mm      Re H       Im H     |ΔH|      bound")
    for f in FREQUENCIES:
        delta = max(abs(points[f, t] - model[f, t]) for t in TIP)
        for t in (4, 32):
            h, error = ratio(points, f, t, radius)
            reference, _ = ratio(model, f, t, 0)
            print(
                f"{f:3}      {delta:10.6f}     {t:4}  {h.real:10.6f} {h.imag:10.6f} "
                f"{abs(h - reference):9.6f} {error:9.6f}"
            )


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("readings", nargs="?", type=Path, help="MHz,tip_mm,s11_re,s11_im at 50 ohms")
    cli.add_argument("--radius", type=float, help="absolute complex reading uncertainty radius")
    args = cli.parse_args()
    if args.readings and args.radius is None:
        cli.error("give --radius for the supplied readings")
    model = predicted()
    points = measurements(args.readings) if args.readings else model
    if not args.readings:
        print("Synthetic control using the nominal predictions as readings")
    analyze(points, model, args.radius if args.radius is not None else 0.001)


if __name__ == "__main__":
    main()
