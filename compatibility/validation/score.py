"""Compute deferred physical diagnostics from saved probes. No solver required."""

import argparse
import csv
from dataclasses import replace
import json
import math
from pathlib import Path

from .protocol import (
    LINE_STEPS_PPM,
    ideal_line_ohm,
    line_from_ports,
    line_from_slope,
    small_loop_ohm,
    trials,
)

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "evidence" / "pynec.csv"
NBS = HERE.parents[1] / "benchmarks" / "nbs" / "nbs.csv"
COLUMNS = (
    "case",
    "frequency_mhz",
    "segments",
    "R_ohm",
    "X_ohm",
    "R2_ohm",
    "X2_ohm",
    "max_current_deviation",
    "peak_dbi",
    "power_2deg",
    "power_1deg",
    "power_05deg",
)


def read_rows(path):
    """Require a complete set. Missing, duplicated and mislabeled runs cannot score."""
    expected = {t.name: t for t in trials()}
    values = {}
    with path.open(newline="") as f:
        reader = csv.DictReader(f)
        if reader.fieldnames != list(COLUMNS):
            raise ValueError("Wrong header")
        for row in reader:
            name = row.pop("case")
            if name not in expected:
                raise ValueError(f"Unknown or repeated case {name}")
            t = expected.pop(name)
            extra = COLUMNS[5:7] if t.family == "line" else COLUMNS[7:8]
            required = set(COLUMNS[1:5]) | set(COLUMNS[8:] if t.needs_gain else extra)
            if None in row or set(k for k, v in row.items() if v != "") != required:
                raise ValueError(f"Unexpected or missing columns in {name}")
            numbers = {k: float(v) for k, v in row.items() if v}
            if numbers.keys() != required or not all(math.isfinite(x) for x in numbers.values()):
                raise ValueError(f"Expected finite data in {name}")
            if numbers["segments"] != t.segments or not math.isclose(
                numbers["frequency_mhz"], t.mhz, rel_tol=1e-10
            ):
                raise ValueError(f"Wrong frequency or segment count in {name}")
            if t.needs_gain and (
                min(numbers[k] for k in COLUMNS[9:]) < 0 or numbers["peak_dbi"] <= -900
            ):
                raise ValueError(f"Invalid gain data in {name}")
            if numbers.get("max_current_deviation", 0) < 0:
                raise ValueError(f"Negative maximum absolute deviation in {name}")
            values[t] = numbers
    if expected:
        raise ValueError(f"Missing {len(expected)} cases including {next(iter(expected))}")
    return values


def impedance(row):
    return complex(row["R_ohm"], row["X_ohm"])


def line_metrics(t, rows):
    impedances = []
    common = []
    for step in LINE_STEPS_PPM:
        y = []
        for sign in (-1, 1):
            r = rows[replace(t, ppm=sign * step)]
            admittance, imbalance = line_from_ports(impedance(r), complex(r["R2_ohm"], r["X2_ohm"]))
            y.append(admittance)
            common.append(imbalance)
        impedances.append(line_from_slope(*y, step))
    z0 = impedances[-1]
    ideal = ideal_line_ohm(t.ratio)
    return dict(
        mesh=t.mesh,
        kernel=t.variant,
        spacing_diameters=t.ratio,
        z0_ohm=z0,
        ideal_ohm=ideal,
        error_rel=z0 / ideal - 1,
        step_change_rel=abs(impedances[-2] / z0 - 1),
        coarsest_change_rel=abs(impedances[0] / z0 - 1),
        common_mode_max=max(common),
    )


def power_metrics(t, r):
    p = r["power_05deg"]
    z = impedance(r)
    if not z:
        raise ValueError(f"Zero impedance in {t.name}")
    lossless = t.family == "feed" or "_pec_" in t.variant
    return dict(
        case=t.name,
        ratio=p,
        grid_change_abs=abs(p - r["power_1deg"]),
        coarse_change_abs=abs(p - r["power_2deg"]),
        lossless=lossless,
        imbalance_abs=abs(p - 1) if lossless else max(0, p - 1),
        G_mS=(1000 / z).real,
        B_mS=(1000 / z).imag,
    )


def loop_metrics(t, r):
    ideal = small_loop_ohm(t.mesh, t.ratio)
    z = impedance(r)
    # This floor is a reporting rule, not a numerical uncertainty estimate.
    floor = max(1e-14, 100 * math.ulp(1.0) * abs(z))
    compare = t.ratio <= 0.02 and ideal > floor
    return dict(
        case=t.name,
        leading_term_ohm=ideal,
        error_ohm=z.real - ideal,
        error_rel=z.real / ideal - 1 if compare else None,
        R_negative=z.real < 0,
        X_noninductive=z.imag <= 0,
        X_per_electrical_length=z.imag / t.ratio,
        max_current_deviation=r["max_current_deviation"],
    )


def score(rows):
    result = {"line": [], "feed": [], "loop": [], "taper": []}
    previous = {}
    for t in trials():
        if t.family == "line":
            if t.ppm == LINE_STEPS_PPM[-1]:
                line = line_metrics(t, rows)
                key = (t.variant, t.ratio)
                old = previous.get(key)
                line["mesh_change_rel"] = None if old is None else abs(old / line["z0_ohm"] - 1)
                previous[key] = line["z0_ohm"]
                result["line"].append(line)
        elif t.family == "loop":
            loop = loop_metrics(t, rows[t])
            control = impedance(rows[replace(t, ratio=0.01)]).imag / 0.01
            if control <= 0:
                raise ValueError(f"Non-inductive loop control at mesh {t.mesh}")
            loop["X_scaling_error_rel"] = loop["X_per_electrical_length"] / control - 1
            result["loop"].append(loop)
        else:
            result[t.family].append(power_metrics(t, rows[t]))
    return result


def nbs(path=NBS):
    """Independent range checks. Never read expected values from a candidate table."""
    with NBS.open(newline="") as f:
        refs = {int(r["elements"]): r for r in csv.DictReader(f) if r["scenario"] == "nominal"}
    with path.open(newline="") as f:
        rows = [r for r in csv.DictReader(f) if r["scenario"] == "nominal"]
    if sorted(int(r["elements"]) for r in rows) != sorted(refs):
        raise ValueError("Require all six nominal NBS cases exactly once")
    errors = {}
    for row in rows:
        n = int(row["elements"])
        ref = refs[n]
        if float(row["boom"]) != float(ref["boom"]):
            raise ValueError(f"Wrong boom length for {n} elements")
        relative = float(row["antenna_dBi"]) - float(row["reference_dBi"])
        errors[n] = {"gain_db": relative - float(ref["NBS_dBd"])}
        if n in (3, 5):
            for metric in ("E_deg", "H_deg", "front_back_db"):
                errors[n][metric] = float(row[metric]) - float(ref["NBS_" + metric])
        if not all(math.isfinite(x) for x in errors[n].values()):
            raise ValueError(f"Nonfinite NBS result at {n} elements")
    return errors


def box_errors(path):
    """Compare candidate Z to approximate admittance from Burke figures 3.1.3–4."""
    with (HERE / "evidence" / "box.csv").open(newline="") as f:
        ref = {
            (r["position"], int(r["frequency_mhz"])): complex(
                float(r["G_mS_approx"]), float(r["B_mS_approx"])
            )
            for r in csv.DictReader(f)
        }
    errors = []
    with path.open(newline="") as f:
        for row in csv.DictReader(f):
            key = (row["position"], int(row["frequency_mhz"]))
            z = complex(float(row["R_ohm"]), float(row["X_ohm"]))
            if key not in ref or not z or not math.isfinite(abs(z)):
                raise ValueError(f"Invalid or repeated box record {key}")
            difference = 1000 / z - ref.pop(key)
            errors.append(
                dict(
                    position=key[0],
                    frequency_mhz=key[1],
                    G_error_mS=difference.real,
                    B_error_mS=difference.imag,
                )
            )
    if ref:
        raise ValueError(f"Missing {len(ref)} box records")
    return errors


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("table", nargs="?", type=Path, default=ARCHIVE)
    parser.add_argument("--nbs", type=Path, help="Also score an NBS table in the study format")
    parser.add_argument("--box", type=Path, help="Also score center and corner box impedances")
    parser.add_argument("--json", action="store_true", help="Show every result")
    args = parser.parse_args()
    data = read_rows(args.table)
    report = score(data)
    if args.nbs:
        report["nbs"] = nbs(args.nbs)
    if args.box:
        report["box"] = box_errors(args.box)
    if args.json:
        print(json.dumps(report, indent=2, allow_nan=False))
        return
    print(f"{len(data)} complete probe rows. Deferred diagnostics only.")
    for r in report["line"]:
        if r["kernel"] == "thin" and r["mesh"] == 401:
            print(
                f"s/d {r['spacing_diameters']:4g}  {r['z0_ohm']:7.2f} ohm, ideal "
                f"{r['ideal_ohm']:7.2f} ohm, discrepancy {r['error_rel']:+.2%}"
            )
    for k in ("feed", "taper"):
        r = max(report[k], key=lambda x: x["imbalance_abs"])
        print(f"Largest {k} power discrepancy {r['imbalance_abs']:.2%} on {r['case']}")
    loops = report["loop"]
    print(f"{sum(r['R_negative'] for r in loops)} of {len(loops)} loop resistances below zero")
    if args.box:
        worst = max(math.hypot(r["G_error_mS"], r["B_error_mS"]) for r in report["box"])
        print(f"Largest difference from transcribed box admittance {worst:.2f} mS")
    if args.nbs:
        print(
            "NBS nominal mean absolute gain difference "
            f"{sum(abs(r['gain_db']) for r in report['nbs'].values()) / 6:.3f} dB"
        )


if __name__ == "__main__":
    main()
