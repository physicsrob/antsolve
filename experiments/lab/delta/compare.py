"""Compare separate figure readings at their actual abscissas. No model fitting."""

import argparse
from collections import defaultdict
from math import isfinite, sqrt
from pathlib import Path
from statistics import mean

from .check import FULL, OLD, wide, write
from .curves import CENTRE, HERE, MHZ, read, tracks

LINES = (50, 75, 100, 150)


def line_range(box, z0, component):
    """Project any lossless line phase onto one ordinate, in mS."""
    # At fixed |B|, |Gamma| has one interior minimum in G>0.
    # Its maximum is attained at a corner of the admittance box.
    if box["G"][0] <= 0:
        raise ValueError("line test requires positive conductance")
    unit = 1000 / z0
    rho = max(
        abs((unit - complex(g, b)) / (unit + complex(g, b))) for g in box["G"] for b in box["B"]
    )
    if component == "G":
        low = (1 - rho) / (1 + rho)
        return unit * low, unit / low
    maximum = unit * 2 * rho / (1 - rho**2)
    return -maximum, maximum


def outside(reading, uncertainty, interval):
    lo, hi = interval
    return max(0.0, reading - uncertainty - hi, lo - reading - uncertainty)


def readings(path, old=False):
    groups = defaultdict(list)
    for row in read(path):
        x, y = float(row["length_over_lambda"]), float(row["read_mS"])
        dx, dy = (0.003, 0.2) if old else (float(row["dx"]), float(row["dy_mS"]))
        component = row["component"]
        if component not in ("G", "B") or not all(isfinite(v) for v in (x, y, dx, dy)):
            raise ValueError(f"invalid reading in {path}")
        if dx < 0 or dy < 0:
            raise ValueError("negative plot uncertainty")
        groups[row["source"]].append((component, x, y, dx, dy))
    return groups


def compare(name, source, data, curves, whole):
    """Keep each ordinate separate, even at nearly equal frequencies."""
    base = "inch" if name == "miller_burke" else "sheet"
    records = []
    for part, x, obs, dx, dy in data:
        left, right = x - dx, x + dx
        central = CENTRE[0] <= left and right <= CENTRE[1]
        row = dict(
            plot=name,
            source=source,
            component=part,
            x=x,
            read_mS=obs,
            dx=dx,
            dy_mS=dy,
            band="central" if central else "wing",
        )
        for case in FULL:
            if not central and case != "sheet":
                continue
            c = curves[case] if central else whole
            prediction = c(x)
            err = (prediction.real if part == "G" else prediction.imag) - obs
            box = c.box(left, right)
            row[case] = err
            row[case + "_miss"] = outside(obs, dy, box[part])
            if central and case == base:
                for z in LINES:
                    row[f"line{z}"] = outside(obs, dy, line_range(box, z, part))
        records.append(row)
    return records


def rms(rows, key):
    return sqrt(mean(r[key] ** 2 for r in rows)) if rows else None


def metrics(rows, name):
    low = [r for r in rows if r["x"] < 0.435]
    high = [r for r in rows if r["x"] >= 0.435]
    out = dict(
        plot=rows[0]["plot"],
        source=rows[0]["source"],
        case=name,
        readings=len(rows),
        misses=sum(r[name + "_miss"] > 0 for r in rows),
        worst_miss_mS=max(r[name + "_miss"] for r in rows),
    )
    for part in ("G", "B"):
        for label, group in (("all", rows), ("low", low), ("high", high)):
            selected = [r for r in group if r["component"] == part]
            out[f"rms_{part}_{label}_mS"] = rms(selected, name)
    return out


def calibrations(rows):
    out = dict(plot=rows[0]["plot"], source=rows[0]["source"], n=len(rows))
    base = "inch" if out["plot"] == "miller_burke" else "sheet"
    g = [r for r in rows if r["component"] == "G"]
    out["n_G"] = len(g)
    out["shunt_misses"] = sum(r[base + "_miss"] > 0 for r in g)
    for z in LINES:
        out[f"miss_{z}"] = sum(r[f"line{z}"] > 0 for r in rows)
        out[f"max_{z}_mS"] = max(r[f"line{z}"] for r in rows)
    return out


def landmarks(rows, x_nominal):
    b = sorted((r for r in rows if r["component"] == "B"), key=lambda r: r["x"])
    g = max((r for r in rows if r["component"] == "G"), key=lambda r: r["read_mS"])
    brackets = [(a, c) for a, c in zip(b, b[1:]) if a["read_mS"] > 0 >= c["read_mS"]]
    if len(brackets) != 1:
        raise ValueError(f"ambiguous B crossing in {rows[0]['plot']}")
    a, c = brackets[0]
    x = a["x"] + (c["x"] - a["x"]) * a["read_mS"] / (a["read_mS"] - c["read_mS"])
    left = max(r["x"] - r["dx"] for r in b if r["read_mS"] > r["dy_mS"])
    right = min(r["x"] + r["dx"] for r in b if r["read_mS"] < -r["dy_mS"])
    if not left <= x <= right:
        raise ValueError("inconsistent sign bracket")
    return dict(
        plot=g["plot"],
        source=g["source"],
        x_zero=x,
        MHz=x * MHZ,
        sign_lo=left,
        sign_hi=right,
        x_largest_G=g["x"],
        largest_G_mS=g["read_mS"],
        implied_scaled_length_mm=203.2 * x_nominal / x,
    )


def horizontal_scales(rows, curves):
    """Post-hoc exclusion using a near-zero marker and two upper-side points."""
    b = sorted((r for r in rows if r["component"] == "B"), key=lambda r: r["x"])
    near = min(b, key=lambda r: abs(r["read_mS"]))
    lo = near["x"] - near["dx"]
    hi = near["x"] + near["dx"]
    if 0.9 * lo < CENTRE[0] or 1.1 * hi > CENTRE[1]:
        raise ValueError("central grid does not cover the proposed ±10% scale range")
    for name in FULL:
        c = curves[name]
        root = c.crossing()
        left = c.box(CENTRE[0], root - 0.001)["B"]
        right = c.box(root + 0.001, CENTRE[1])["B"]
        # Any feasible factor must map the near-zero marker into the
        # small remaining interval. Carry *all* such factors forward.
        for region in (left, right):
            if not outside(near["read_mS"], near["dy_mS"], region):
                raise ValueError("cannot confine the near-zero marker")
        a, d = (root - 0.001) / hi, (root + 0.001) / lo
        for marker in b[-2:]:
            bounds = c.box(a * (marker["x"] - marker["dx"]), d * (marker["x"] + marker["dx"]))
            yield dict(
                plot=near["plot"],
                case=name,
                near_x=near["x"],
                nearest_low_B_mS=left[0],
                nearest_high_B_mS=right[1],
                scale_lo=a,
                scale_hi=d,
                length_lo_mm=203.2 * a,
                length_hi_mm=203.2 * d,
                test_x=marker["x"],
                min_B_mS=bounds["B"][0],
                max_B_mS=bounds["B"][1],
                read_B_mS=marker["read_mS"],
                dy_mS=marker["dy_mS"],
                miss_mS=outside(marker["read_mS"], marker["dy_mS"], bounds["B"]),
            )


def compact(rows):
    def show(value):
        if value is None:
            return ""
        return f"{value:.6f}" if isinstance(value, float) else str(value)

    keys = list(dict.fromkeys(k for row in rows for k in row))
    return [{k: show(r.get(k)) for k in keys} for r in rows]


def report(folder, fixture):
    curves = tracks(folder)
    whole = wide(folder, curves["sheet"])
    mismatches, scores, shifts, planes, scales = [], [], [], [], []
    paths = [
        ("archive", OLD),
        ("jiao", fixture / "jiao.csv"),
        ("jiao", fixture / "trace.csv"),
        ("miller_burke", fixture / "miller_burke.csv"),
    ]
    for name, path in paths:
        for source, data in readings(path, old=name == "archive").items():
            values = compare(name, source, data, curves, whole)
            rows = [r for r in values if r["band"] == "central"]
            mismatches.extend(values)
            scores.extend(metrics(rows, case) for case in FULL)
            base = "inch" if name == "miller_burke" else "sheet"
            shifts.append(landmarks(rows, curves[base].crossing()))
            if source == "measurement":
                planes.append(calibrations(rows))
                if name != "archive":
                    scales.extend(horizontal_scales(rows, curves))
    return {
        "ordinates": compact(mismatches),
        "scores": compact(scores),
        "landmarks": compact(shifts),
        "planes": compact(planes),
        "scale": compact(scales),
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--folder", type=Path, default=HERE)
    cli.add_argument("--fixture", type=Path, default=HERE.parent / "fixture")
    cli.add_argument("--write", type=Path)
    args = cli.parse_args()
    for name, rows in report(args.folder, args.fixture).items():
        if args.write:
            args.write.mkdir(parents=True, exist_ok=True)
            write(args.write / (name + ".csv"), rows)
        elif rows != read(args.folder / (name + ".csv")):
            raise ValueError(f"stale {name} records")
        print(name, len(rows))
