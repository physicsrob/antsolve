"""Replay the 14 frozen Hynes and Vaughan comparisons. No network or EM calculation."""

import argparse
from cmath import exp
import csv
from hashlib import sha256
from math import isfinite, pi
from pathlib import Path
from statistics import mean, median
import sys

from ..paired.native import rows
from .default import trials

HERE = Path(__file__).resolve().parent
ORDER = ("nec2", "opennec", "default", "research")
PLANES = {"corrected": 1, "raw": 0, "reversed": -1}
FROZEN = {
    "reserve": "9e094e7fda31b3ad528c899a2327edc6505d5c0e63a8413e8e21b595238e0b57",
    "predictions": "720daa38146bc07bfc3db310a26182a1b491762ba810e93054c7597c226ed4e9",
    "default": "b520f27c05efb8813dfcf37b21cc4d70e92c14cd643485a1e751de233b6c8f84",
    "grid": "148e9980aa48debf06415aee5b3a21fc40580d2782663703597d237c5d5863b1",
    "plane": "45551e3271127068a6de34a766d7dace11be9bc5ad4867fc3949c1e379da5d0b",
    "samples": "0e87eb5b0ae1ddce2c91e658a70aa16087ece4cc02132fb94e42c1f33fa34cd8",
}


def verified(group):
    path = HERE / f"{group}.csv"
    if sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() != FROZEN[group]:
        raise ValueError(f"check frozen data for {group}")
    return rows(path)


def reflection(z):
    return (z - 50) / (z + 50)


def impedance(g):
    return 50 * (1 + g) / (1 - g)


def read(row):
    f = round(float(row["MHz"]) * 1e6)
    lo, hi = int(row["lo_Hz"]), int(row["hi_Hz"])
    if not lo <= f < hi or hi - lo != 500000:
        raise ValueError("required adjacent analyzer samples")
    a, b = (complex(float(row[k + "_re"]), float(row[k + "_im"])) for k in ("lo", "hi"))
    g = a + (b - a) * ((f - lo) / (hi - lo))
    if not abs(g) < 1:
        raise ValueError("expected a passive antenna")
    return g


def plane_values(g, mhz, offset_mm):
    phase = (4 * pi * mhz * 1e6 * offset_mm * 1e-3) / 299792458
    return {k: impedance(g * exp(1j * sign * phase)) for k, sign in PLANES.items()}


def score(geometry, sample, program, role, row):
    if not geometry["OSF_id"] == sample["OSF_id"] == row["OSF_id"]:
        raise ValueError("wrong measurement file")
    target = "filename" if role == "filename" else "table"
    f = float(geometry[target + "_MHz"])
    if sample["role"] != target or not float(row["MHz"]) == float(sample["MHz"]) == f:
        raise ValueError("wrong frequency")
    g = read(sample)
    z = complex(float(row["R_ohm"]), float(row["X_ohm"]))
    if not isfinite(abs(z)) or z.real <= 0:
        raise ValueError("nonpassive or invalid prediction")
    predicted = reflection(z)
    if program == "research":
        supplied = complex(float(row["real_S11"]), float(row["imag_S11"]))
        if abs(predicted - supplied) > 1e-12:
            raise ValueError("unexpected reference impedance")
    if program == "default":
        if not (0 <= float(row["residual"]) < 1e-4 and abs(float(row["power_defect"])) < 1e-3):
            raise ValueError("unresolved coaxial prediction")
    result = dict(
        OSF_id=geometry["OSF_id"],
        disk_radius_mm=geometry["disk_mm"],
        length_mm=geometry["length_mm"],
        wire_radius_mm=geometry["radius_mm"],
        offset_mm=geometry["offset_mm"],
        MHz=f,
        solver=program,
        variant=role,
        level=row.get("level", ""),
        pin_radius_mm=row.get("pin_mm", ""),
        segments=row.get("segments", ""),
        grid_area_ratio=row.get("area_ratio", ""),
        raw_S11_re=g.real,
        raw_S11_im=g.imag,
        measured_abs_S11=abs(g),
        predicted_abs_S11=abs(predicted),
        abs_error=abs(abs(predicted) - abs(g)),
        predicted_R_ohm=z.real,
        predicted_X_ohm=z.imag,
        power_ratio=row.get("power_ratio", ""),
        coarse_power_ratio=row.get("coarse_power_ratio", ""),
        power_defect=row.get("power_defect", row.get("balance", "")),
        residual=row.get("residual", ""),
    )
    for name, measured in plane_values(g, f, float(geometry["offset_mm"])).items():
        delta = z - measured
        for field, val in (
            ("R", measured.real),
            ("X", measured.imag),
            ("dR", delta.real),
            ("dX", delta.imag),
            ("abs_dZ", abs(delta)),
        ):
            result[f"{name}_{field}_ohm"] = val
    return result


def dataset():
    stations = verified("reserve")
    if len({r["OSF_id"] for r in stations}) != len(stations) or len(stations) != 14:
        raise ValueError("expected fourteen unique antenna geometries")
    data = {k: verified(k) for k in FROZEN if k != "reserve"}
    widths = dict(samples=2, default=5, predictions=4, grid=4, plane=6)
    if any(len(data[k]) != 14 * n for k, n in widths.items()):
        raise ValueError("unpaired experiment or control")
    for i, station in enumerate(stations):
        block = {k: data[k][i * n : (i + 1) * n] for k, n in widths.items()}
        samples = {v["role"]: v for v in block["samples"]}
        values = {}

        def include(name, role, r):
            sample = samples["filename" if role == "filename" else "table"]
            if (name, role) in values:
                raise ValueError("duplicate prediction")
            values[name, role] = score(station, sample, name, role, r)

        for group, name in (("default", "default"), ("predictions", "research")):
            expected = list(trials(station))[: widths[group]]
            for (role, _, pin, level), r in zip(expected, block[group], strict=True):
                if (
                    r.get("model", role) != role
                    or abs(float(r["pin_mm"]) - pin) > 1e-10
                    or int(r["level"]) != level
                ):
                    raise ValueError("incorrect mesh, feed or variant")
                include(name, role, r)
        for r in block["grid"]:
            include(r["solver"], {"1": "coarser", "2": "nominal"}[r["level"]], r)
        for r in block["plane"]:
            role = {"11": "plane_11", "15": "plane", "21": "plane_21"}[r["segments"]]
            include(r["solver"], role, r)
        if len(values) != 19 or any((s, "nominal") not in values for s in ORDER):
            raise ValueError("missing primary or control")
        yield values


def write_csv(stream, data):
    writer = csv.DictWriter(stream, list(data[0]["default", "nominal"]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(r for case in data for r in case.values())


def report(data):
    for name in ORDER:
        points = [v[name, "nominal"] for v in data]
        print(
            name, "mean absolute reflection magnitude error", mean(r["abs_error"] for r in points)
        )
        for radius in ("0.5", "0.35", "0.25"):
            errors = [r["abs_error"] for r in points if r["wire_radius_mm"] == radius]
            print(radius, len(errors), "median and max", median(errors), max(errors))
        for k in PLANES:
            print(
                k,
                "mean absolute Z error, mean signed R and X differences (ohm)",
                *(
                    round(mean(r[f"{k}_{part}_ohm"] for r in points), 5)
                    for part in ("abs_dZ", "dR", "dX")
                ),
            )
        for role in ("coarser", "finer", "pin", "filename", "plane", "plane_11", "plane_21"):
            other = [v[name, role] for v in data if (name, role) in v]
            if not other:
                continue
            shifts = [
                abs(a["predicted_abs_S11"] - b["predicted_abs_S11"])
                for a, b in zip(points, other, strict=True)
            ]
            print(
                role,
                "mean error",
                round(mean(r["abs_error"] for r in other), 6),
                "max magnitude change",
                round(max(shifts), 6),
            )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--csv", action="store_true")
    args = cli.parse_args()
    comparisons = list(dataset())
    if args.csv:
        write_csv(sys.stdout, comparisons)
    else:
        report(comparisons)
