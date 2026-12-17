"""Compare the 1981 numeric cards and controls in fresh, bounded Fortran runs."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import re
import subprocess

from compatibility.fortran import driver
from compatibility.fortran.build import digest
from compatibility.fortran.pilot import listing_hash
from compatibility.models import observations as obs
from experiments.check_reports import input_rows

from . import cards, ground, restore

EVIDENCE = cards.HERE / "evidence"


def write_tsv(path, rows):
    with path.open("w", encoding="ascii", newline="") as file:
        writer = csv.DictWriter(file, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run(base, output, program, name, deck, jobs=1):
    directory = output / "runs" / program / name
    directory.mkdir(parents=True)
    (directory / "case.nec").write_bytes(deck)
    if name == "guide10":
        printed = program not in restore.PORTS
        soil = ground.SAMPLE if printed else ground.GROUND.stdin(driver.FREE)
        driver.invoke(base / "somnec2d", soil, directory)
        if (directory / "SOM2D.OUT").is_file() != printed:
            raise ValueError("ground grid print selection changed")
        ground.verify((directory / driver.FREE.table).read_bytes())
    exe = output / "build" / program / program if "-" in program else base / program
    failure = (program, name) == ("nec81", "minus")
    status = 0
    try:
        driver.invoke(exe, driver.INPUT, directory)
    except subprocess.CalledProcessError as exc:
        if (
            not failure
            or b"Bad value during integer read" not in (directory / "nec81.stderr").read_bytes()
        ):
            raise
        status = exc.returncode
    report = (directory / "case.out").read_text(encoding="ascii")
    if failure:
        if not status or obs.EN.search(report) or obs.TRAILER.search(report):
            raise ValueError("expected an integer read failure before EN")
        shape = "-"
    else:
        shape = obs.shape(report, jobs)
        if name == "guide10" and "SOMMERFELD SOLUTION" not in report:
            raise ValueError("missing requested ground solution")
    index = {p.name: digest(p) for p in sorted(directory.iterdir()) if p.is_file()}
    (directory / "hashes.json").write_text(json.dumps(index, indent=2) + "\n")
    row = dict(
        program=program,
        name=name,
        status=status,
        segments_patches=shape,
        input_sha256=index["case.nec"],
        listing_sha256=listing_hash(report),
    )
    if name.startswith("guide"):
        row["grid_sha256"] = index.get(driver.FREE.table, "-")
    return report, row


def guide_runs(base, output):
    reports, comparisons = [], []
    checkpoints = list(cards.checkpoints())
    for name, jobs, control, fixed, ink in cards.guides():
        for port in restore.PORTS:
            trials = [
                (port, name, control),
                (port + "-i3", name, fixed),
                (port + "-bz", name, fixed),
            ]
            if ink != fixed:
                trials.append((port + "-i3", name + "-positive", ink))
            for program, label, deck in trials:
                report, row = run(base, output, program, label, deck, jobs)
                reports.append(row)
                if program == port:
                    baseline = row["listing_sha256"]
                if (row["listing_sha256"] == baseline) != (label == name):
                    raise ValueError(f"unexpected listing comparison for {program} {label}")
                if program != port + "-i3":
                    continue
                chunks = obs.NX.split(report)
                for item in checkpoints:
                    if item["name"] != name:
                        continue
                    result = obs.compare(chunks[int(item["job"]) - 1], item)
                    value, imag, error, verdict = result
                    comparisons.append(
                        dict(
                            program=program,
                            name=label,
                            id=item["id"],
                            page=item["page"],
                            metric=item["metric"],
                            expected=item["value"],
                            expected_imag=item["imag"],
                            observed=value,
                            observed_imag=imag if imag != "" else "-",
                            error=error or "-",
                            verdict=verdict,
                        )
                    )
    if len({r["grid_sha256"] for r in reports if r["name"] == "guide10"}) != 1:
        raise ValueError("ground grid depends on the print option")
    return reports, comparisons


def probe_inputs():
    for name, deck in cards.probes().items():
        # No free-field parse when NS and X are adjacent without a separator.
        for port in restore.PORTS:
            if name not in ("minus", "zero"):
                yield port, name, deck
            yield port + "-i3", name, deck
            yield port + "-bz", name, deck
        if name in ("base", "zero", "minus"):
            yield "nec81", name, deck
            if name != "base":
                adapted, _ = driver.prepare(deck, driver.FIXED)
                yield "nec81", name + "-adapted", adapted


def probe_runs(base, output):
    rows = []
    for program, name, deck in probe_inputs():
        report, row = run(base, output, program, name, deck)
        if row["status"] or name == "sc":
            row.update(x1_m="-", volts="-", amps="-", amps_imag="-", ohms="-", ohms_imag="-")
        else:
            x = re.search(r"(?m)^ +1 +(-?\d+\.\d+) ", report)[1]
            ((_, _, voltage, current, z, _),) = input_rows(report)
            row.update(
                x1_m=x,
                volts=voltage.real,
                amps=current.real,
                amps_imag=current.imag,
                ohms=z.real,
                ohms_imag=z.imag,
            )
        rows.append(row)
    return rows


def replay(base, output, fc=None):
    output.mkdir(parents=True)
    record = restore.variants(base, output / "build", fc)
    evidence = output / "evidence"
    evidence.mkdir()
    (evidence / "build.json").write_text(json.dumps(record, indent=2, sort_keys=True) + "\n")
    reports, comparisons = guide_runs(base, output)
    write_tsv(evidence / "guides.tsv", reports)
    write_tsv(evidence / "comparisons.tsv", comparisons)
    probes = probe_runs(base, output)
    write_tsv(evidence / "probes.tsv", probes)
    print(len(reports), "guide runs including two sign controls")
    print(len(dict(ground.samples())), "printed complex ground samples matched")
    for port in restore.PORTS:
        print(
            port,
            dict(
                Counter(
                    row["verdict"]
                    for row in comparisons
                    if row["program"] == port + "-i3" and row["name"] in cards.PRINTED
                )
            ),
        )
    print(len(probes), "diagnostic runs including one expected integer read error")
    return evidence


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--output", type=Path, default=Path(".build/lineage"))
    parser.add_argument("--fc", help="compiler used in the parent build")
    parser.add_argument(
        "--check", action="store_true", help="compare to the archived Ubuntu results"
    )
    args = parser.parse_args()
    evidence = replay(args.build.resolve(), args.output.resolve(), args.fc)
    if args.check:
        if {p.name for p in evidence.iterdir()} != {p.name for p in EVIDENCE.iterdir()}:
            raise SystemExit("archived evidence file set differs")
        for path in sorted(evidence.iterdir()):
            if path.read_bytes() != (EVIDENCE / path.name).read_bytes():
                raise SystemExit(f"archived evidence differs for {path.name}")


if __name__ == "__main__":
    main()
