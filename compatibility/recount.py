"""Recount paired feed and total power gain cells in a completed Antsolve replay.

Run python3 -B -S recount.py /path/to/complete-replay. Standard library only.
Uses suite tables for inventory, paths and input digests. Reads printed values
directly from native and candidate reports, preserving order within each table.
Only the two named table types in the current wire study are supported.
"""

import argparse
from collections import Counter
import csv
from decimal import Decimal
from hashlib import sha256
from pathlib import Path

EXPECTED = {
    "fixed": dict(pairs=106, feeds=142, feeds_different=142, gains=238698, gains_different=14022),
    "free": dict(pairs=107, feeds=143, feeds_different=143, gains=244158, gains_different=17178),
}


def read_table(path):
    with path.open(encoding="ascii", newline="") as file:
        yield from csv.DictReader(file, delimiter="\t" if path.suffix == ".tsv" else ",")


def trials(run):
    base = run / "printed-candidate"
    for row in read_table(base / "results.tsv"):
        name, family = row["name"], row["family"]
        work = base / family / name
        if row["source"] == "control":
            ref = work
        elif row["source"] == "public":
            ref = run / "surfaces" / "runs" / name / "nec"
        elif row["source"] == "guide":
            ref = run / "printed-guide" / "runs" / "nec" / name
        else:
            group = {"height": "heights", "network": "networks"}.get(family, family)
            ref = run / "historical" / group / name / "printed"
        yield "fixed", row, work / "candidate.out", ref / "nec.stdout", ref / "nec.stdin"
    for suite in ("study", "public"):
        for row in read_table(run / suite / "comparison.csv"):
            if row["profile"] != "nec2dx" or (suite == "public" and row["family"] != "dx"):
                continue
            work = run / suite / "nec2dx" / row["family"] / row["name"]
            yield "free", row, work / "candidate.out", work / "case.out", work / "case.nec"


def cells(path):
    lines = path.read_text("ascii").splitlines()
    for i, line in enumerate(lines):
        if line.strip() == "- - - ANTENNA INPUT PARAMETERS - - -":
            group, j = "feeds", i + 4
            if "IMPEDANCE (OHMS)" not in lines[i + 2]:
                raise ValueError(f"{path} bad feed heading")
        elif line.strip() == "- - - RADIATION PATTERNS - - -":
            group, j = "gains", i + (8 if "RANGE=" in lines[i + 1] else 5)
            if "POWER GAINS" not in lines[j - 3] or "TOTAL" not in lines[j - 2]:
                raise ValueError(f"{path} bad power gain heading")
        else:
            continue
        start = j
        while j < len(lines) and lines[j].strip() and not lines[j].startswith(" ***** DATA"):
            row = lines[j]
            if len(row) != 120:
                raise ValueError(f"{path}:{j+1} bad row width")
            if group == "feeds":
                key = (int(row[:6]), int(row[6:12]))
                value = (Decimal(row[60:72]), Decimal(row[72:84]))
            else:
                key = (Decimal(row[:8]), Decimal(row[8:17]))
                value = (Decimal(row[36:44]),)
            if not all(x.is_finite() for x in value):
                raise ValueError(f"{path}:{j+1} nonfinite field")
            yield (group, j - start, key), value
            j += 1
        if j == start:
            raise ValueError(f"{path} empty section")


def recount(run):
    keys = {"fixed": set(), "free": set()}
    totals = {"fixed": Counter(), "free": Counter()}
    for profile, row, candidate, reference, deck in trials(run):
        key = row["family"] if row["family"] != "dx" else "public", row["name"]
        if key in keys[profile]:
            raise ValueError(f"duplicate {profile} {key}")
        keys[profile].add(key)
        if row["candidate"] != "completed":
            continue
        if (
            row["reference"] != "completed"
            or sha256(deck.read_bytes()).hexdigest() != row["input_sha256"]
        ):
            raise ValueError(f"unverified run {deck}")
        tally = Counter(pairs=1)
        for (x, a), (y, b) in zip(cells(candidate), cells(reference), strict=True):
            if x != y:
                raise ValueError(f"{candidate} {x} differs from {y}")
            tally[x[0]] += 1
            tally[x[0] + "_different"] += a != b
        if not tally["feeds"]:
            raise ValueError(f"no feed table in {candidate}")
        if profile == "fixed":
            expected = tuple(int(row[k]) for k in ("feeds", "directions", "changed_total_gains"))
            actual = tuple(tally[k] for k in ("feeds", "gains", "gains_different"))
            if expected != actual:
                raise ValueError(f"fixed {key} recorded {expected}, counted {actual}")
        totals[profile].update(tally)
    if len(keys["fixed"]) != 150 or keys["fixed"] != keys["free"]:
        raise ValueError("study inventory differs")
    return totals


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path)
    parser.add_argument("--check", action="store_true", help="require the full study counts")
    args = parser.parse_args()
    for profile, counts in recount(args.run).items():
        print(profile, dict(counts))
        if args.check and dict(counts) != EXPECTED[profile]:
            raise ValueError(f"unexpected recount for {profile}")
