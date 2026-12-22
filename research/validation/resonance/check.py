"""Replay every search in standard Python and score the actual re-solved roots."""

from argparse import ArgumentParser
from collections import defaultdict
import csv
from math import ceil, isclose, isfinite, pi
from pathlib import Path
from statistics import mean

from ..square.wire import TABLE
from . import cut
from .predict import COLUMNS
from .search import (
    HEIGHTS,
    LIGHT,
    MAX_STEP,
    MAX_X,
    SOLVERS,
    Unresolved,
    crossing,
    design_mhz,
    sweep,
)

HERE = Path(__file__).resolve().parent
KEYS = [(h, s, n) for h in HEIGHTS for s in SOLVERS for n in (1, 2)]


def size(h, solver, level, f):
    """Reconstruct the fixed screen size without a solver or a measured frequency search."""
    if solver != "default":

        def steps(n):
            return max((4, 6)[n - 1], ceil((8, 10)[n - 1] * 610 * f / LIGHT - 1e-10))

        n = steps(level)
        depth = 0
        while 610 / (steps(1) * 2**depth) > 4 * pi * 3.175:
            depth += 1
        # Refining the four central cells bisects 12 sides and adds 16 spokes.
        return 8 * n * n + 4 * n + 28 * depth + round(h / 9.525 - 0.5) + 1
    # Count edges internal to an eighth of the surface using triangle incidences.
    i = level - 1
    q = max((6, 9)[i], ceil((5, 8)[i] * 1220 * f / LIGHT))
    m = level
    intervals = (10, 16)[i] + max((12, 20)[i], ceil(h / (12, 8)[i])) + 2 * (4, 8)[i]
    faces = q * q + m * (1 + 2 * intervals)
    free_edges = 3 * q + 2 * intervals + m
    return (3 * faces - free_edges) // 2


def validate(row, key, count):
    h, solver, _ = key
    common = ("MHz", "span_mm", "size", "image_R_ohm", "image_X_ohm", "power_defect")
    if "cut_mm" in row:
        common = (*common, "cut_mm")
    wire, sheet = ("power_ratio", "coarse_power_ratio"), ("residual", "reciprocity")
    wanted, blank = (sheet, wire) if solver == "default" else (wire, sheet)
    if any(row[k] != "" for k in blank) or any(
        not isfinite(float(row[k])) for k in (*common, *wanted)
    ):
        raise ValueError(f"invalid or nonfinite reading {key}")
    span = h / (2 * round(h / 9.525 - 0.5) + 1)
    if int(row["size"]) != count or not isclose(float(row["span_mm"]), span, rel_tol=1e-13):
        raise ValueError(f"screen or feed changed during the search {key}")
    defect = float(row["power_defect"])
    if float(row["image_R_ohm"]) <= 0 or defect < 0:
        raise ValueError(f"invalid passive terminal or power defect {key}")
    if solver == "default":
        if not (
            0 <= float(row["residual"]) < 1e-7
            and 0 <= float(row["reciprocity"]) < 1e-4
            and defect < 1e-3
        ):
            raise ValueError(f"failed surface consistency check {key}")
    else:
        power, sparse = (float(row[k]) for k in wire)
        if min(power, sparse) <= 0 or not isclose(abs(power - 1), defect, abs_tol=1e-14):
            raise ValueError(f"inconsistent wire power integral {key}")


def replay(key, data, reference=None):
    """Return the directly evaluated result, or preserve an unresolved search."""
    h, solver, level = key
    if reference is None:
        axis = "MHz"
        f = design_mhz(h)
        initial = sweep(h, level)
    else:
        axis = "cut_mm"
        f, start = reference[key]
        initial = cut.initial(h, start)
        if any(float(row["MHz"]) != f for row in data):
            raise ValueError(f"design target changed {key}")
        if not data or any(str(v) != data[0][k] for k, v in start.items()):
            raise ValueError(f"bad starting point for inverse cut {key}")
    count = size(h, solver, level, f)
    records = {}

    def evaluate(x):
        if len(records) >= len(data) or x != float(data[len(records)][axis]):
            raise ValueError(f"missing or unexpected {axis} {x} in {key}")
        row = data[len(records)]
        validate(row, key, count)
        records[x] = row
        return float(row["image_X_ohm"])

    try:
        value = crossing(evaluate, initial)
    except Unresolved as exc:
        result = None, str(exc)
    else:
        # Check the archived direct sign observations separately from the search.
        x0 = float(records[value]["image_X_ohm"])
        if abs(x0) > MAX_X or not any(
            0 < abs(x / value - 1) <= MAX_STEP
            and (x - value) * float(row["image_X_ohm"]) > 0
            and x0 * float(row["image_X_ohm"]) <= 0
            for x, row in records.items()
        ):
            raise ValueError(f"unconfirmed direct crossing {key}")
        result = records[value], "ok"
    if len(records) != len(data):
        raise ValueError(f"extra samples in {key}")
    return result


def trace(paths, inverse):
    groups = defaultdict(list)
    for path in paths:
        with path.open(newline="") as file:
            rows = csv.DictReader(file)
            if rows.fieldnames != (cut.TRACE if inverse else COLUMNS):
                raise ValueError(f"wrong columns in {path}")
            for row in rows:
                if None in row or None in row.values():
                    raise ValueError(f"truncated or extra columns in {path}")
                key = (int(row["height_mm"]), row["solver"], int(row["level"]))
                groups[key].append(row)
    if groups.keys() != set(KEYS):
        raise ValueError(f"wrong set of searches {groups.keys() ^ set(KEYS)}")
    return groups


def compare(groups, inverse):
    """Join measurements after all forward searches, including unsuccessful ones."""
    reference = cut.anchors() if inverse else None
    results = {k: replay(k, groups[k], reference) for k in KEYS}
    with TABLE.open() as file:
        measured = [(int(r["height_mm"]), float(r["MHz"])) for r in csv.DictReader(file)]
    if tuple(h for h, _ in measured) != HEIGHTS:
        raise ValueError("heights differ from Mann's table")
    axis = "cut_mm" if inverse else "MHz"
    for h, f in measured:
        for s in SOLVERS:
            row, status = results[h, s, 2]
            rough, rough_status = results[h, s, 1]
            answer = float(row[axis]) if row else None
            coarse = float(rough[axis]) if rough else None
            shift = answer - coarse if answer and coarse else None
            record = dict(height_mm=h, solver=s, measured_MHz=f)
            if inverse:
                record.update(
                    cut_mm=answer,
                    error_mm=answer - h if answer else None,
                    coarse_mm=coarse,
                    mesh_change_mm=shift,
                )
                threshold = 1.0
            else:
                shift = 100 * shift / answer if shift is not None else None
                record.update(
                    predicted_MHz=answer,
                    error_pct=100 * (answer / f - 1) if answer else None,
                    coarse_MHz=coarse,
                    mesh_change_pct=shift,
                )
                threshold = 0.25
            for name in ("image_R_ohm", "image_X_ohm", "power_defect"):
                record[name] = float(row[name]) if row else None
            yield dict(
                record,
                status=status,
                coarse_status=rough_status,
                mesh_flag=int(abs(shift) > threshold) if shift is not None else None,
                power_flag=int(record["power_defect"] > 0.01) if row else None,
            )


def write(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def cut_sensitivity(data, wire):
    """Vary each as-built length by up to 1 mm, using the same rod for both models."""
    errors = {(r["height_mm"], r["solver"]): r["error_mm"] for r in data}
    bounds = []
    for h in HEIGHTS:
        m, w = errors[h, "default"], errors[h, wire]
        # |m - offset| - |w - offset| is monotone between the two predictions
        # and constant outside them, so both extremes occur at endpoints.
        endpoints = [abs(m - offset) - abs(w - offset) for offset in (-1, 1)]
        bounds.append((min(endpoints), max(endpoints)))
    return tuple(mean(side) for side in zip(*bounds))


def report(data, inverse):
    quantity, field = ("cut (mm)", "error_mm") if inverse else ("frequency (%)", "error_pct")
    with TABLE.open() as file:
        resistance = {
            int(r["height_mm"]): float(r["measured_image_R_ohm"]) for r in csv.DictReader(file)
        }
    for s in SOLVERS:
        rows = [r for r in data if r["solver"] == s and r["status"] == "ok"]
        print(f"{s} {quantity}: {len(rows)}/{len(HEIGHTS)} resolved")
        if rows:
            errors = [abs(r[field]) for r in rows]
            print(f"  mean absolute error {mean(errors):.5f}, maximum {max(errors):.5f}")
            if inverse:
                print("  outside 1 mm", sum(e > 1 for e in errors))
            else:
                delta = [abs(r["image_R_ohm"] - resistance[r["height_mm"]]) for r in rows]
                print(
                    f"  mean absolute resistance error at predicted resonance {mean(delta):.4f} ohm"
                )
            refined = [r for r in rows if r["coarse_status"] == "ok"]
            if refined:
                shift = "mesh_change_mm" if inverse else "mesh_change_pct"
                print(f"  largest mesh change {max(abs(r[shift]) for r in refined):.5f}")
            for flag in ("power_flag", "mesh_flag"):
                print(f"  {flag}", [r["height_mm"] for r in rows if r[flag]])
    if inverse and all(r["status"] == "ok" for r in data):
        for wire in ("nec2", "opennec"):
            lo, hi = cut_sensitivity(data, wire)
            print(f"  Antsolve minus {wire} mean absolute cut error, {lo:+.4f} to {hi:+.4f} mm")


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--frequency", type=Path, nargs="+", help="fresh traces for all three solvers")
    cli.add_argument("--length", type=Path, nargs="+", help="fresh traces for all three solvers")
    cli.add_argument(
        "--export", type=Path, help="save combined traces and comparisons to a directory"
    )
    args = cli.parse_args()
    for inverse, paths, raw, scored in (
        (False, args.frequency, "frequency.csv", "comparison.csv"),
        (True, args.length, "length.csv", "cuts.csv"),
    ):
        groups = trace(paths or [HERE / raw], inverse)
        data = list(compare(groups, inverse))
        if args.export:
            args.export.mkdir(exist_ok=True, parents=True)
            write(args.export / raw, [r for k in KEYS for r in groups[k]])
            write(args.export / scored, data)
        if not args.export:
            with (HERE / scored).open() as file:
                for r, stored in zip(data, csv.DictReader(file), strict=True):
                    for k, v in r.items():
                        if isinstance(v, float):
                            if not isclose(v, float(stored[k]), abs_tol=1e-6 if paths else 1e-12):
                                raise ValueError(f"changed {scored} {k} at {r['height_mm']} mm")
                        elif ("" if v is None else str(v)) != stored[k]:
                            raise ValueError(f"changed {scored} {k} at {r['height_mm']} mm")
        report(data, inverse)


if __name__ == "__main__":
    main()
