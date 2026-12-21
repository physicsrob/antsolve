"""Replay numerical controls and display the external comparison separately."""

import argparse
from collections import defaultdict
from math import isfinite, log10
from pathlib import Path

from ..delta.curves import Curve, admittance, read
from .curves import HERE, tracks, translate
from .report import report


def geometry(row):
    return row["case"], float(row["x"]), int(row["level"])


def maximum(title, values, bound):
    print(f"{title:34s} {len(values):3}  max {max(values):.6g}  limit {bound:.2g}")
    if not all(isfinite(v) and 0 <= v <= bound for v in values):
        raise ValueError(title)


def numerical(folder):
    curves = tracks(folder)
    groups = {
        part: read(folder / (part + ".csv"))
        for part in ("reference", "screen", "curves", "extension", "controls")
    }
    if [len(group) for group in groups.values()] != [5, 44, 132, 6, 43]:
        raise ValueError("incomplete meridian records")
    residual, flux, cutoff, power = [], [], [], []
    direct = {}
    for group in groups.values():
        for r in group:
            work = float(r["accepted_mW"])
            if not work > 0:
                raise ValueError("expected a passive monopole")
            gamma = complex(float(r["gamma_re"]), float(r["gamma_im"]))
            if abs(gamma) >= 1:
                raise ValueError("expected a radiating load")
            power.append(abs(admittance(r).real * abs(1 + gamma) ** 2 / work - 1))
            residual.append(float(r["residual"]))
            cutoff.append(abs(float(r["cutoff_error"])))
            flux.append(abs(float(r["radiated_mW"]) / work - 1))
            if not float(r["depth_mm"]):
                key = geometry(r)
                if key in direct:
                    raise ValueError(f"duplicate case {key}")
                direct[key] = admittance(r)
    maximum("equation residual", residual, 1e-4)
    maximum("TEM to image power", power, 1e-12)
    maximum("hemisphere power discrepancy", flux, 0.001)
    maximum("first radial cutoff vs Bessel", cutoff, 0.001)
    mesh = [abs(y - direct[n, x, 1]) for (n, x, level), y in direct.items() if level == 2]
    maximum("mesh change (mS)", mesh, 0.05)
    interpolation, correction, terminal, waves = [], [], [], []
    for row in groups["controls"]:
        name, x, level = geometry(row)
        y = admittance(row)
        if float(row["depth_mm"]):
            reference = direct[name, x, level]
            terminal.append(abs(y - reference))
            for location in ("mid", "remote"):
                estimate = complex(float(row[location + "_G_mS"]), float(row[location + "_B_mS"]))
                terminal.append(abs(estimate - reference))
            waves.extend(
                [
                    float(row["incident_error"]),
                    abs(float(row["input_mW"]) / float(row["accepted_mW"]) - 1),
                ]
            )
            continue
        if level == 1:
            interpolation.append(abs(y - curves[name](x)))
        expected = [name] if name != "continuation" else [name, "plane-6.35", "plane-12.7"]
        for case in expected:
            curve = curves[case]
            if abs(x - curve.crossing()) < 1e-10:
                shifted = (
                    translate(y, x, float(row["z0"]), float(case[5:]))
                    if case.startswith("plane")
                    else y
                )
                correction.append(abs(shifted.imag / curve.slope(x).imag))
    if len(terminal) != 18 or len(correction) != 26:
        raise ValueError("missing feed or crossing checks")
    maximum("interpolation (mS)", interpolation, 0.05)
    maximum("estimated zero movement (x)", correction, 0.0002)
    maximum("line and terminal planes (mS)", terminal, 0.01)
    maximum("line amplitude and power", waves, 1e-5)
    return direct


def boundary(folder, direct):
    rows = read(folder / "independent.csv")
    data = defaultdict(dict)
    errors = defaultdict(list)
    for r in rows:
        n = int(r["n"])
        name, x = r["case"], float(r["x"])
        data[n][name, x] = y = admittance(r)
        reference = "bare" if name == "transparent" else name
        errors[n].append(abs(y - direct[reference, x, 1]))
    if len(rows) != 14 or len(data[24]) != 7 or data[12].keys() != data[24].keys():
        raise ValueError("incomplete boundary controls")
    maximum("surface vs meridian n=12 (mS)", errors[12], 0.05)
    maximum("surface vs meridian n=24 (mS)", errors[24], 0.05)
    maximum(
        "transparent interface (mS)",
        [abs(d["bare", 0.43] - d["transparent", 0.43]) for d in data.values()],
        0.05,
    )


def external(folder):
    rows = [
        r
        for part in ("reference", "extension")
        for r in read(folder / (part + ".csv"))
        if int(r["level"]) == 1
    ]
    z0 = float(rows[0]["z0"])
    c = Curve({float(r["x"]): admittance(r) for r in rows})

    def rho(x, reference=z0):
        v = c(x) * reference * 0.002
        return abs((1 - v) / (1 + v))

    i = min(range(len(c.x)), key=lambda i: rho(c.x[i]))
    if not 0 < i < len(c.x) - 1:
        raise ValueError("reflection minimum not bracketed")
    lo, hi = c.x[i - 1], c.x[i + 1]
    for _ in range(50):
        p, q = (2 * lo + hi) / 3, (lo + 2 * hi) / 3
        if rho(p) < rho(q):
            hi = q
        else:
            lo = p
    x = (lo + hi) / 2
    f = x * 299.8 / (1000 * 0.0625)
    # Linearly interpolate broadside directivity only near the minimum.
    db = {float(r["x"]): float(r["dBi"]) for r in rows}
    left = max(v for v in db if v <= x)
    right = min(v for v in db if v > x)
    gain = db[left] + (x - left) / (right - left) * (db[right] - db[left])
    freq = abs(f / 2.133 - 1)
    print(f"Vacuum minimum at {f:.6f} GHz, 20 log10 |S11| = {20 * log10(rho(x)):.3f} dB")
    print(
        f"Published 2.133 GHz, discrepancy {freq:.3%}, limit 2%  {'PASS' if freq <= 0.02 else 'FAIL'}"
    )
    print(
        f"Directivity {gain:.4f} dBi vs 5.172, limit 0.1 dB  {'PASS' if abs(gain - 5.172) <= 0.1 else 'FAIL'}"
    )
    # Diagnostic only. The article quotes a nominal impedance and specifies a
    # finite frequency grid. Sample the interpolant only inside our sweep.
    grid = [1 + i * 2.5 / 300 for i in range(301)]
    inside = [(f, f * 1000 * 0.0625 / 299.8) for f in grid]
    for z in (z0, 37.5):
        _, best = min((rho(x, z), f) for f, x in inside if c.x[0] <= x <= c.x[-1])
        print(f"Published grid, {z:.3f} ohms, in-band minimum at {best:.6f} GHz")
    return freq <= 0.02 and abs(gain - 5.172) <= 0.1


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("folder", nargs="?", type=Path, default=HERE)
    cli.add_argument("--require-external", action="store_true")
    args = cli.parse_args()
    direct = numerical(args.folder)
    boundary(args.folder, direct)
    for name, rows in report(args.folder).items():
        if rows != read(args.folder / (name + ".csv")):
            raise ValueError(f"stale table {name}")
    if not external(args.folder) and args.require_external:
        raise SystemExit("External vacuum benchmark outside the specified limits")
