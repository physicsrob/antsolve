"""Published guide anchors and deliberate listing corruptions for a full study run."""

import argparse
import cmath
import csv
from functools import lru_cache
import math
from pathlib import Path

from .reports import compare_reports, read_report


def _phasor(row, index):
    return cmath.rect(row[index], math.radians(row[index + 1]))


def guide_values(report):
    """Select the thirteen published observations by trigger, segment and position."""
    required = [
        ("GE", "segment", 7),
        ("XQ", "frequency", 1),
        ("XQ", "feed", 1),
        ("XQ", "current", 7),
        ("XQ", "power", 5),
        ("NE", "feed", 1),
        ("NE", "current", 7),
        ("NE", "charge", 7),
        ("NE", "power", 5),
        ("NE", "NE", 15),
    ]
    if [(t.trigger, t.kind, len(t.rows)) for t in report.tables] != required:
        raise ValueError("wrong guide job shape")
    got = {}
    for t in report.tables[1:]:
        row = t.rows[0]
        if t.frequency_mhz != 299.8 or t.job != 1:
            raise ValueError("wrong guide frequency or job")
        if t.kind == "feed":
            if row[:4] != (0, 4, 1, 0):
                raise ValueError("wrong guide source")
            got[t.trigger, "feed"] = complex(*row[6:8])
        if t.kind in ("charge", "current"):
            if [r[:2] for r in t.rows] != [(i, 0) for i in range(1, 8)]:
                raise ValueError("wrong guide segment sequence")
            got[t.trigger, "first_" + t.kind] = complex(*row[6:8])
        if t.kind == "power":
            got[t.trigger, "input_W"] = complex(row[0])
            got[t.trigger, "radiated_W"] = complex(t.rows[1][0])
            if t.trigger == "NE":
                got[t.trigger, "wire_loss_W"] = complex(t.rows[2][0])
        if t.kind == "NE":
            for i, point in enumerate(t.rows):
                if point[:2] != (0.001, 0) or abs(point[2] - i * 0.01786) > 0.00005001:
                    raise ValueError("wrong guide near-field coordinates")
            got["NE", "Ez_feed"] = _phasor(row, 7)
            got["NE", "Ex_mid"] = _phasor(t.rows[7], 3)
            got["NE", "Ez_tip"] = _phasor(t.rows[-1], 7)
    return got


def guide(directory):
    source = Path(__file__).resolve().parents[1] / "benchmarks/results/guide.csv"
    with source.open() as f:
        targets = list(csv.DictReader(f))
    for profile in ("nec2dx", "nec2d", "nec81"):
        style = "fixed" if profile == "nec81" else "free"
        root = directory / profile / "guide" / "example1"
        results = {
            key: guide_values(read_report((root / name).read_text("ascii")))
            for key, name in (("reference", "case.out"), ("candidate", "candidate.out"))
        }
        anchors = {
            (r["trigger"], r["metric"]): complex(
                float(r["published_real"]), float(r["published_imag"])
            )
            for r in targets
            if r["style"] == style
        }
        if len(anchors) != 13 or any(
            values.keys() != anchors.keys() for values in results.values()
        ):
            raise ValueError("missing guide anchor")
        for key, target in anchors.items():
            row = dict(
                profile=profile,
                style=style,
                trigger=key[0],
                metric=key[1],
                published_real=target.real,
                published_imag=target.imag,
            )
            for label, values in results.items():
                value = values[key]
                row[label + "_real"] = value.real
                row[label + "_imag"] = value.imag
                row[label + "_rel"] = abs(value - target) / abs(target)
            yield row


def mutations(get):
    """Modify copies of the listing under test. Never modify any retained report."""

    def change(lines, i, j, *new):
        changed = lines[:i] + list(new) + lines[j:]
        if changed == lines:
            raise AssertionError("mutation made no change")
        return "\n".join(changed) + "\n"

    def locate(lines, token):
        return next(i for i, line in enumerate(lines) if token in line)

    def replace(lines, token, replacement):
        i = locate(lines, token)
        return change(lines, i, i + 1, lines[i].replace(token, replacement, 1))

    name = "fr_rp"
    lines = get(name).splitlines()
    n = locate(lines, "FREQUENCY=")
    yield name, "wrong_frequency", "identity", replace(lines, "2.0000E+02 MHZ", "1.0000E+02 MHZ")
    yield name, "missing_frequency", "identity", change(lines, n, n + 1)
    yield name, "missing_frequency_title", "identity", change(lines, n - 2, n - 1)
    yield name, "missing_wavelength", "identity", change(lines, n + 1, n + 2)
    yield name, "altered_echo", "identity", replace(lines, "2.00000E+02", "4.00000E+02")
    yield name, "changed_gain_basis", "identity", replace(lines, "MAJOR   MINOR", "VERT.   HOR. ")
    k = locate(lines, "RADIATION PATTERNS")
    i = locate(lines, " DEGREES  DEGREES ") + 1
    yield name, "missing_pattern", "identity", change(lines, k, i + 5)
    yield name, "duplicate_pattern", "identity", change(lines, k, k, *lines[k : i + 5], "")
    yield name, "reordered_angles", "identity", change(lines, i, i + 2, lines[i + 1], lines[i])
    yield name, "truncated_pattern_row", "identity", change(lines, i, i + 1, lines[i][:-1])
    yield name, "nonnumeric_gain", "identity", change(
        lines, i, i + 1, lines[i][:36] + "********" + lines[i][44:]
    )
    yield name, "changed_gain", "value", change(
        lines, i + 2, i + 3, lines[i + 2][:36] + "   99.88" + lines[i + 2][44:]
    )
    yield name, "changed_sense", "value", change(
        lines, i + 2, i + 3, lines[i + 2][:66] + "LEFT  " + lines[i + 2][72:]
    )
    yield name, "changed_tilt", "value", change(
        lines, i + 2, i + 3, lines[i + 2][:55] + "    23.45" + lines[i + 2][64:]
    )
    yield name, "missing_terminator", "identity", change(
        lines, locate(lines, "   EN   "), len(lines)
    )
    name = "phased"
    lines = get(name).splitlines()
    i = locate(lines, "(WATTS)") + 1
    yield name, "swapped_feeds", "identity", change(lines, i, i + 2, lines[i + 1], lines[i])
    yield name, "wrong_feed_tag", "identity", change(lines, i, i + 1, "    99" + lines[i][6:])
    yield name, "wrong_feed_segment", "identity", change(
        lines, i, i + 1, lines[i][:6] + "     3" + lines[i][12:]
    )
    yield name, "changed_impedance", "value", change(
        lines, i, i + 1, lines[i][:60] + " 9.87654E+03" + lines[i][72:]
    )
    i = locate(lines, "I-   I    I+") + 1
    yield name, "broken_connection", "identity", change(
        lines, i, i + 1, lines[i][:88] + "    0" + lines[i][93:]
    )
    name = "example1"
    lines = get(name).splitlines()
    i = locate(lines, "COULOMBS/METER") + 2
    yield name, "empty_charge", "identity", change(lines, i, i + 7)
    yield name, "wrong_charge_phase", "value", change(lines, i, i + 1, lines[i][:84] + "  111.113")
    i = locate(lines, "VOLTS/M   DEGREES") + 1
    yield name, "dropped_near_sample", "identity", change(lines, i + 7, i + 8)
    yield name, "wrong_near_unit", "identity", replace(lines, "VOLTS/M", " AMPS/M")
    yield name, "changed_near_phase", "value", change(
        lines, i, i + 1, lines[i][:98] + "  11.25" + lines[i][105:]
    )
    yield name, "bad_power_units", "identity", replace(lines, " WATTS", " VOLTS")
    name = "fr_ne_nh_rp"
    lines = get(name).splitlines()
    i = locate(lines, "WHEN MULTIPLE")
    yield name, "missing_overwrite_warning", "identity", change(lines, i, i + 2)


def challenges(get):
    expected = lru_cache(maxsize=1)(lambda name: read_report(get(name)))
    for name, label, required, corrupt in mutations(get):
        original = expected(name)
        try:
            errors = compare_reports(read_report(corrupt), original)
        except ValueError as exc:
            outcome = "identity"
            detail = str(exc)
        else:
            outcome = "value" if errors["different_fields"] else "miss"
            detail = str(errors["different_fields"]) + " changed fields"
        yield dict(name=name, mutation=label, expected=required, observed=outcome, detail=detail)


def check(directory):
    families = {"example1": "guide", "phased": "core"}
    for profile in ("nec2dx", "nec2d", "nec81"):
        for file in ("case.out", "candidate.out"):

            def get(name):
                return (
                    directory / profile / families.get(name, "control") / name / file
                ).read_text("ascii")

            for row in challenges(get):
                yield dict(profile=profile, listing=file, **row)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("directory", type=Path)
    args = ap.parse_args()
    for name, fn in (("guide", guide), ("challenges", check)):
        rows = list(fn(args.directory))
        with (args.directory / (name + ".csv")).open("w", newline="") as f:
            writer = csv.DictWriter(f, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(name, len(rows))
        if name == "challenges" and any(r["observed"] != r["expected"] for r in rows):
            raise SystemExit(1)


if __name__ == "__main__":
    main()
