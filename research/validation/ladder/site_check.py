"""Recalculate wall, orientation and mesh comparisons. Uses only the standard library."""

import csv
import math
from argparse import ArgumentParser
from dataclasses import dataclass
from pathlib import Path

from .cuts import GUIDES, Z, Balance

HERE = Path(__file__).resolve().parent
LINES = tuple(f"{v}_{arm}" for arm in ("equal", "offset") for v in ("line", "axial", "cells"))
CASES = (*GUIDES, *LINES, "order_equal", "narrow_equal", "local_equal", "local_offset")
PROFILES = [(c, s) for c in CASES for s in ("no_wall", "wall")] + [("guide_equal", "air")]
TRANSFERS = [(c, s) for c in ("short_equal", "mirror_offset") for s in ("no_wall", "wall")]


def subtract(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def peak(values):
    return max(map(abs, values))


def norm(values):
    return math.hypot(*map(abs, values))


def rms(values):
    return norm(values) / math.sqrt(len(values))


def cancellation(common, differential):
    """Worst relative error multiplier for independent perturbations of each leg."""
    return (abs(common + differential) + abs(common - differential)) / (2 * abs(common))


def monitor_average(c):
    """Integrate each quadratic from its values at 0, 0.5 and 1 m from z = 8 m."""
    length = 1.26
    w1 = 2 * length - 4 * length**2 / 3
    w2 = -length / 2 + 2 * length**2 / 3
    return (1 - w1 - w2) * c[12] + w1 * (c[11] + c[13]) / 2 + w2 * (c[10] + c[14]) / 2


def read(path):
    with path.open(newline="") as src:
        return list(csv.DictReader(src))


def archive(source, destination):
    destination.mkdir(exist_ok=True, parents=True)
    for name, keys, prefix in (("profiles", PROFILES, ""), ("transfer", TRANSFERS, "transfer_")):
        rows = []
        for case, state in keys:
            (row,) = read(source / f"{prefix}{case}_{state}.csv")
            if (row["case"], row["state"]) != (case, state):
                raise ValueError("wrong checkpoint")
            rows.append(row)
        with (destination / f"{name}.csv").open("x", newline="") as dst:
            writer = csv.DictWriter(dst, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


@dataclass
class Profile:
    power: Balance
    C: tuple
    D: tuple


def profiles(rows, *, expected=PROFILES):
    by_key = {}
    for row in rows:
        key = (row["case"], row["state"])
        if key in by_key or key not in expected:
            raise ValueError(f"unknown or repeated case {key}")
        energy = [
            float(row[n])
            for n in ("accepted_W", "sky_W", "soil_W", "copper_W", "jacket_W", "wall_W")
        ]
        p = Balance(complex(row["impedance"]), *energy, float(row["residual"]))
        legs = [
            [complex(row[f"{side}_{i}_A"]) for i in range(len(Z))] for side in ("plus", "minus")
        ]
        if (
            not all(
                math.isfinite(abs(v))
                for v in [p.impedance, p.residual, *energy, *legs[0], *legs[1]]
            )
            or p.impedance.real <= 0
            or p.accepted_W <= 0
            or min(energy) < 0
            or not 0 <= p.residual <= 1e-8
            or p.discrepancy > 0.001
            or not math.isclose(0.5 * (1 / p.impedance).real, p.accepted_W, rel_tol=1e-10)
        ):
            raise ValueError(f"invalid power, residual or data in {key}")
        common, differential = zip(
            *(((a + b) / 2, (a - b) / 2) for a, b in zip(*legs, strict=True))
        )
        if key[0].endswith("equal") and key[1] == "no_wall" and peak(common) >= 1e-10:
            raise ValueError(f"lost arm symmetry in {key}")
        by_key[key] = Profile(p, common, differential)
    if set(by_key) != set(expected):
        raise ValueError("missing profile")
    return by_key


def controls(data, transfer):
    # Reproduce the previous public 8 m cuts, including polarity and leg order.
    for label, suffix in (("guide", "_guide"), ("fine", "")):
        (ref,) = read(HERE.parents[2] / f"experiments/sleeve/site/copper{suffix}.csv")
        for state, prefix in (("no_wall", "base_"), ("wall", "")):
            sample = data[label + "_equal", state]
            for field, value, tol in (
                ("C", sample.C[12], 1e-12),
                ("D", sample.D[12], 1e-12),
                ("Z", sample.power.impedance, 1e-6),
            ):
                expected = complex(
                    float(ref[prefix + field + "_re"]), float(ref[prefix + field + "_im"])
                )
                if abs(value - expected) > tol:
                    raise ValueError(f"8 m reference changed {label} {state} {field}")
    mirror = []
    for state in ("no_wall", "wall"):
        a, b = (data[name + "_offset", state] for name in ("guide", "mirror"))
        mirror.extend([peak(subtract(a.D, b.D)), peak(subtract(a.C, (-v for v in b.C)))])
    if max(mirror) >= 1e-10:
        raise ValueError("rotation/polarity check failed")
    if sorted((r["case"], r["state"]) for r in transfer) != sorted(TRANSFERS):
        raise ValueError("missing or repeated reciprocal drive")
    differences = []
    for row in transfer:
        avg, direct, reverse = (
            complex(row[field + "_A"]) for field in ("average", "forward", "reverse")
        )
        integral = monitor_average(data[row["case"], row["state"]].C)
        errors = [abs(integral - value) for value in (avg, direct, reverse)]
        if not all(d < 1e-10 for d in errors):
            raise ValueError("mean common current disagrees with drive transfer")
        differences.extend(errors)
    return max(mirror), max(differences)


def channels(data, case):
    a, b = (data[case, s] for s in ("no_wall", "wall"))
    return dict(C0=a.C, C=b.C, delta_C=subtract(b.C, a.C), D0=a.D, D=b.D)


def comparisons(data):
    for arm in ("equal", "offset"):
        rows = [("fine", "line"), ("guide", "fine"), ("axial", "line"), ("cells", "line")]
        rows += [("edge", "guide"), ("local", "line"), ("edge", "local")]
        if arm == "equal":
            rows += [("order", "line"), ("short", "guide"), ("narrow", "line"), ("short", "narrow")]
        for lhs, rhs in rows:
            a, b = (channels(data, name + "_" + arm) for name in (lhs, rhs))
            for key, v in b.items():
                if arm == "equal" and key == "C0":
                    continue
                target = None
                if lhs in ("fine", "guide", "axial", "cells"):
                    target = 0.02 if lhs == "fine" else 0.01
                    if key.startswith("D"):
                        target = 0.005
                error = subtract(a[key], v)
                yield (arm, lhs, rhs, key), (norm(error) / norm(v), target, peak(error))


def report(data, transfer):
    mirror, reciprocity = controls(data, transfer)
    print("Maximum rotation and reciprocal drive error (A)", mirror, reciprocity)
    print(
        "Largest no-wall symmetric current (A)",
        max(peak(p.C) for (k, v), p in data.items() if v == "no_wall" and k.endswith("_equal")),
    )
    ghost = data["guide_equal", "air"].C
    print(
        "Air-filled peak (A), relative norm",
        peak(ghost),
        norm(ghost) / norm(data["guide_equal", "wall"].C),
    )
    print(
        "Maximum relative power error, linear residual",
        max(v.power.discrepancy for v in data.values()),
        max(v.power.residual for v in data.values()),
    )
    for case in CASES:
        channels_by_name = channels(data, case)
        print(
            case,
            "RMS of C0/C/ΔC/D0/D (µA)",
            *(f"{rms(x) * 1e6:.5f}" for x in channels_by_name.values()),
        )
    for key, (error, target, maximum) in comparisons(data):
        print(
            *key,
            f"{100 * error:.5f}%  maximum change {maximum * 1e6:.5f} µA",
            "MISS" if target and error > target else "",
        )
    for arm in ("equal", "offset"):
        a, b = (channels(data, m + "_" + arm) for m in ("fine", "line"))
        factors = [cancellation(c, d) for c, d in zip(a["C"], a["D"], strict=True)]
        print(
            arm,
            "cancellation at 8 m, worst and height",
            factors[12],
            max(factors),
            Z[factors.index(max(factors))],
        )
        for method, baseline in (
            ("fine", "line"),
            ("guide", "line"),
            ("guide", "fine"),
            ("edge", "guide"),
            ("edge", "fine"),
            ("line", "local"),
            ("edge", "local"),
        ):
            x, y = (channels(data, m + "_" + arm)["delta_C"] for m in (method, baseline))
            relative = [abs(u / v - 1) for u, v in zip(x, y, strict=True)]
            print(
                method,
                baseline,
                "ΔC",
                "profile relative difference, max pointwise difference and height",
                norm(subtract(x, y)) / norm(y),
                max(relative),
                Z[relative.index(max(relative))],
            )
        da, db = (subtract(x["D"], x["D0"]) for x in (a, b))
        print(
            "Additional ΔD RMS (A) and relative disagreement",
            rms(da),
            rms(db),
            norm(subtract(da, db)) / norm(db),
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--from-directory", type=Path)
    parser.add_argument("--out", type=Path, default=HERE)
    args = parser.parse_args()
    if args.from_directory:
        archive(args.from_directory, args.out)
    report(profiles(read(args.out / "profiles.csv")), read(args.out / "transfer.csv"))
