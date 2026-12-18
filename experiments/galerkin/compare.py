"""Recalculate the dipole screen and signed spectral deviations from the CSVs."""

import argparse
import csv
from math import hypot
from pathlib import Path
import sys
from typing import NamedTuple

EVIDENCE = Path(__file__).with_name("evidence")


class Key(NamedTuple):
    case: str
    hz: int
    count: int
    parts: int
    move: str
    method: str


def read(name, root=EVIDENCE):
    with (root / f"{name}.csv").open(encoding="utf-8") as f:
        yield from csv.DictReader(f)


def records(*names, root=EVIDENCE):
    data = {}
    for name in names:
        for row in read(name, root):
            key = Key(
                row["case"],
                int(row["hz"]),
                int(row["count"]),
                int(row["parts"]),
                row["move"],
                row["method"],
            )
            if key in data:
                raise ValueError(f"duplicate {key}")
            data[key] = row
    return data


def references(root=EVIDENCE):
    return {
        (family, int(row["frequency_hz"])): row
        for family, table in (("single", "reference"), ("pair", "pair_reference"))
        for row in read(table, root)
        if row["study"] == "reference"
    }


def z(row, prefix=""):
    return complex(float(row[prefix + "r_ohm"]), float(row[prefix + "x_ohm"]))


def change(a, b):
    """Symmetric relative difference."""
    return abs(a - b) / max(abs(a), abs(b))


def _field(row, prefix):
    return complex(float(row[prefix + "_real_v"]), float(row[prefix + "_imag_v"]))


def deviations(key, row, reference):
    """Signed difference from the spectral calculation, with separate angle errors."""
    target = z(reference)
    dz = z(row) - target
    dg = float(row["gain90_dbi"]) - float(reference["gain90_dbi"])
    result = dict(
        dr_ohm=dz.real,
        dx_ohm=dz.imag,
        z_error_ohm=abs(dz),
        z_error_pct=100 * abs(dz) / abs(target),
        gain90_delta_db=dg,
    )
    for angle in ("90", "45"):
        expected = []
        diff = []
        for component in ("theta", "phi"):
            if key.case in ("pair", "parallel_lines"):
                base = _field(reference, f"e{angle}_{component}")
            else:
                base = _field(reference, f"e{angle}") if component == "theta" else 0j
            delta = _field(row, f"{component}{angle}") - base
            expected.append(abs(base))
            diff.append(abs(delta))
            result[f"d_{component}{angle}_real_v"] = delta.real
            result[f"d_{component}{angle}_imag_v"] = delta.imag
        # Compare the two-component vector, including the nominally zero component.
        result[f"e{angle}_error_pct"] = 100 * hypot(*diff) / hypot(*expected)
    return result


def errors(data, refs):
    for key, row in data.items():
        if key.case in {"dipole", "half", "graded"}:
            family = "single"
        elif key.case in {"pair", "parallel_lines"}:
            family = "pair"
        else:
            continue
        yield {**key._asdict(), **deviations(key, row, refs[family, key.hz])}


def screen(data, refs):
    """The fixed-count and 24-to-37 tests in protocol.md, by frequency."""
    for family, hz in refs:
        if family != "single":
            continue
        result = dict(hz=hz)
        for test in ("center", "galerkin"):

            def at(n, move="uniform"):
                return z(data[Key("dipole", hz, n, 3, move, test)])

            result[test + "_37_pct"] = 100 * change(at(24), at(37))
            result[test + "_drive_pct"] = 100 * change(at(24), at(24, "drive"))
            result[test + "_error_ohm"] = abs(at(24) - z(refs[family, hz]))
        result["meets"] = int(
            result["galerkin_37_pct"] <= result["center_37_pct"] / 2
            and result["galerkin_drive_pct"] <= result["center_drive_pct"] / 2
            and result["galerkin_error_ohm"] < result["center_error_ohm"]
        )
        yield result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--errors",
        action="store_true",
        help="show individual complex deviations instead of the decision screen",
    )
    parser.add_argument("--evidence", type=Path, default=EVIDENCE)
    args = parser.parse_args()
    rows = records("primary", "graded", root=args.evidence)
    refs = references(args.evidence)
    writer = None
    for row in (errors if args.errors else screen)(rows, refs):
        if writer is None:
            writer = csv.DictWriter(sys.stdout, fieldnames=list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow({k: f"{v:.10g}" if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    main()
