"""Check selected printed values and event order on the 12 NEC2DX smoke decks.

    python3 check.py path/to/reports half phased
    python3 check.py path/to/reports

Reads NAME.out from the given folder. Does not run a solver.
"""

import argparse
import csv
import math
import re
from pathlib import Path

COLUMNS = (
    "case event trigger printed_MHz tag absolute_segment R_ohm X_ohm "
    "directions zenith_dBi theta90_phi0_dBi peak_dBi"
).split()
HERE = Path(__file__).resolve().parent
EMPTY_PORT = ("",) * 4
EMPTY_PATTERN = ("",) * 4


def number(text):
    value = float(text.replace("D", "E"))
    if not math.isfinite(value):
        raise ValueError("nonfinite number")
    return value


def table(lines, start):
    rows = []
    for line in lines[start:]:
        if not line.strip() or line.startswith(" ***** DATA CARD NO."):
            break
        if len(line) != 120:
            raise ValueError("expected NEC2DX columns")
        rows.append(line)
    if not rows:
        raise ValueError("empty table")
    return rows


def pattern(rows):
    ntheta = {5: 5, 1860: 31, 3660: 61}.get(len(rows))
    if ntheta is None:
        raise ValueError(f"unexpected RP length {len(rows)}")
    step = 45 if ntheta == 5 else 3
    gains = []
    for i, row in enumerate(rows):
        if (number(row[:8]), number(row[8:17])) != (step * (i % ntheta), 6 * (i // ntheta)):
            raise ValueError(f"wrong angle in RP row {i + 1}")
        gains.append(number(row[36:44]))
    return len(rows), gains[0], gains[90 // step], max(gains)


def events(text):
    """Keep repeated frequencies, multiple feeds and a late RP at the last frequency."""
    lines = text.splitlines()
    trigger = mhz = None
    for i, line in enumerate(lines):
        echo = re.match(r" \*{5} DATA CARD NO\.\s*\d+\s+([A-Z]{2})\s", line)
        if echo:
            trigger = echo[1]
        elif line.strip().startswith("FREQUENCY="):
            match = re.fullmatch(r"FREQUENCY=\s*(\S+)\s+MHZ", line.strip())
            if not match:
                raise ValueError("bad frequency label")
            mhz = number(match[1])
            yield ("frequency", trigger, mhz, *EMPTY_PORT, *EMPTY_PATTERN)
        elif line.strip() == "- - - ANTENNA INPUT PARAMETERS - - -":
            if i + 3 >= len(lines) or "IMPEDANCE (OHMS)" not in lines[i + 2]:
                raise ValueError("expected feed impedance in ohms")
            for row in table(lines, i + 4):
                tag, segment = int(row[:6]), int(row[6:12])
                # Adjacent E12.5 fields can touch at a negative sign.
                z = number(row[60:72]), number(row[72:84])
                yield ("feed", trigger, mhz, tag, segment, *z, *EMPTY_PATTERN)
        elif line.strip() == "- - - RADIATION PATTERNS - - -":
            if (
                i + 4 >= len(lines)
                or "POWER GAINS" not in lines[i + 2]
                or "TOTAL" not in lines[i + 3]
            ):
                raise ValueError("expected total power gains")
            yield ("RP", trigger, mhz, *EMPTY_PORT, *pattern(table(lines, i + 5)))
    if trigger != "EN" or not re.fullmatch(r" RUN TIME =\s*\d+\.\d+", lines[-1]):
        raise ValueError("missing EN or runtime trailer")


def compare(expected, text):
    observed = list(events(text))
    if len(observed) != len(expected):
        raise ValueError(f"expected {len(expected)} events, got {len(observed)}")
    for i, (row, actual) in enumerate(zip(expected, observed), 1):
        for key, value in zip(COLUMNS[1:], actual, strict=True):
            if row[key] != str(value):
                raise ValueError(f"event {i} {key} expected {row[key]!r}, got {value!r}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reports", type=Path)
    parser.add_argument("cases", nargs="*")
    args = parser.parse_args()
    index = {}
    with (HERE / "expected.csv").open("r", encoding="ascii", newline="") as stream:
        for row in csv.DictReader(stream):
            index.setdefault(row["case"], []).append(row)
    if not index or set(args.cases) - index.keys():
        parser.error("Unknown case or empty expected.csv")
    failed = 0
    for name in args.cases or index:
        try:
            compare(index[name], (args.reports / f"{name}.out").read_text("ascii"))
        except (OSError, ValueError) as exc:
            print(name, exc)
            failed = 1
        else:
            print(name, "selected checks match")
    return failed


if __name__ == "__main__":
    raise SystemExit(main())
