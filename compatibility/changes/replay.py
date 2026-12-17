"""Trace a GM tag difference from the segment table through the selected EX feed."""

import argparse
import json
import math
from pathlib import Path
import re

from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.lineage.replay import write_tsv
from compatibility.models import observations
from experiments.check_reports import input_rows, numbers

HERE = Path(__file__).resolve().parent
PRIMARY = HERE / "gm-zero.nec"
EVIDENCE = HERE / "results.tsv"


def deck(first=0, increment=7, copies=1, last=7, absolute=None):
    """Only the fixed examples below enter Fortran. All lengths are in metres."""
    tag, ordinal = (0, absolute) if absolute else (last or 7, 4)
    lines = [
        "CE GM test",
        f"GW{first:3}    7        0.        0.      -.25        0.        0.       .25      .001",
        f"GM{increment:3}{copies:5}        0.        0.        0.       .35",
    ]
    if last:
        lines.append(
            f"GW{last:3}    7        .9        0.      -.20        .9        0.       .20      .001"
        )
    lines.extend(["GE", f"EX  0{tag:5}{ordinal:5}    0        1.", "XQ", "EN"])
    return ("\n".join(lines) + "\n").encode("ascii")


def cases():
    yield "copy", deck()
    yield "absolute11", deck(absolute=11)
    yield "absolute18", deck(absolute=18)
    yield "zero_increment", deck(increment=0)
    yield "nonzero_tag", deck(first=1, increment=6)
    yield "in_place", deck(copies=0)
    yield "twice", deck(copies=2, last=14)
    yield "no_last", deck(last=0)


def binaries(printed, control):
    nec = (printed / "nec").resolve()
    control = control.resolve()
    build = json.loads((printed / "build.json").read_text())
    reader = json.loads((control.parents[2] / "evidence" / "build.json").read_text())
    for path, name, expected in [
        (nec, "nec", build["executables"]["nec"]["sha256"]),
        (control, "nec2dx-bz", reader["readers"]["nec2dx-bz"]["binary_sha256"]),
    ]:
        if path.name != name or digest(path) != expected:
            raise ValueError(f"unexpected executable {name}")
    return nec, control


def block(text, title, end, width):
    _, after = text.split(title)
    data, _ = after.split(end, 1)
    rows = [numbers(line) for line in data.splitlines() if re.match(r"^ +\d+ ", line)]
    if not rows or any(
        len(row) != width or row[0] != i or not all(map(math.isfinite, row))
        for i, row in enumerate(rows, 1)
    ):
        raise ValueError(f"incomplete {title} rows")
    return rows


def summarize(report):
    """Read geometry even when EX stops the run before a numerical solution."""
    segments = block(report, "SEGMENTATION DATA", "***** DATA CARD NO.", 12)
    if any(not row[-1].is_integer() for row in segments):
        raise ValueError("noninteger tag")
    tags = [int(r[-1]) for r in segments]
    if len(segments) % 7 or tags != [t for t in tags[::7] for _ in range(7)]:
        raise ValueError("expected a constant tag on each seven-segment wire")
    row = dict(
        wire_tags=",".join(map(str, tags[::7])),
        feed_tag="-",
        segment="-",
        x_m="-",
        R_ohm="-",
        X_ohm="-",
        geometry_sha256=sha(json.dumps([s[:-1] for s in segments]).encode()),
        currents_sha256="-",
    )
    feeds = list(input_rows(report))
    if re.search(r"NO SEGMENT HAS AN ITAG OF +7\s*\Z", report):
        if feeds or observations.EN.search(report) or "RUN TIME =" in report:
            raise ValueError("inconsistent stop")
        return dict(outcome="missing_tag", **row)
    if observations.shape(report, 1) != f"{len(segments)}/0" or len(feeds) != 1:
        raise ValueError("expected one complete wire solution")
    tag, index, volts, _, z, _ = feeds[0]
    if not 1 <= index <= len(tags) or tag != tags[index - 1] or volts != 1:
        raise ValueError("inconsistent source identity or drive")
    currents = block(report, "CURRENTS AND LOCATION", "POWER BUDGET", 10)
    if [r[1] for r in currents] != tags:
        raise ValueError("inconsistent tags in current table")
    row.update(
        feed_tag=tag,
        segment=index,
        x_m=segments[index - 1][1],
        R_ohm=z.real,
        X_ohm=z.imag,
        currents_sha256=sha(json.dumps([r[6:] for r in currents]).encode()),
    )
    return dict(outcome="solved", **row)


def replay(printed, control, output):
    programs = binaries(printed, control)
    if PRIMARY.read_bytes() != deck():
        raise ValueError("the published deck differs from the generated one")
    output.mkdir(parents=True)
    hashes = {exe.name: digest(exe) for exe in programs}
    (output / "programs.json").write_text(json.dumps(hashes, indent=2) + "\n")
    rows = []
    for name, data in cases():
        for exe in programs:
            folder = output / name / exe.name
            folder.mkdir(parents=True)
            (folder / "case.nec").write_bytes(data)
            original = exe.name == "nec"
            driver.invoke(exe, data if original else driver.INPUT, folder, timeout=5)
            if (folder / f"{exe.name}.stderr").read_bytes():
                raise ValueError(f"unexpected stderr for {name}, {exe.name}")
            text = (folder / ("nec.stdout" if original else "case.out")).read_text(encoding="ascii")
            status = int((folder / f"{exe.name}.status").read_text())
            rows.append(
                dict(
                    case=name,
                    program=exe.name,
                    status=status,
                    **summarize(text),
                    input_sha256=sha(data),
                )
            )
    dest = output / EVIDENCE.name
    write_tsv(dest, rows)
    return dest


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--printed", type=Path, required=True)
    p.add_argument("--control", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    path = replay(args.printed, args.control, args.output)
    if args.check and path.read_bytes() != EVIDENCE.read_bytes():
        raise ValueError(f"{path} differs from the recorded GM results")
    print(path)
