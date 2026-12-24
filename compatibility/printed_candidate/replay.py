"""Measure the PyTorch wire candidate directly against the printed Fortran program."""

import argparse
from collections import Counter
from pathlib import Path
import re

import torch

from ..fortran import driver
from ..fortran.build import digest, sha
from ..fortran.pilot import listing_hash
from ..historical import replay as history
from ..lineage.replay import write_tsv
from ..limits import PROFILES, VOLTAGE, input_bytes
from ..models.observations import shape
from ..printed import replay as reference
from ..program import parse_program, Unsupported
from ..reports import read_report, compare_reports
from ..writer import archived_listing, records
from . import HERE, trials

# Only disk factorization emits this additional timer in the audited reports.
CPU = re.compile(
    r"(?m)^ CP TIME TAKEN FOR FACTORIZATION = +[0-9]\.\d{5}E[+-]\d\d\n"
    r"(?=\n\n\n {32}- - - MATRIX TIMING - - -\n)"
)
MEASUREMENTS = (
    "width_differences",
    "printed_fields",
    "different_fields",
    "max_port_ohm",
    "impedance_rel",
    "current_rel",
    "RP_field_rel",
    "gain_db",
)
EXTRA = ("layout", "storage", "timers", "tables", "feeds", "directions", "changed_total_gains")


def comments(program):
    # Distinct markers in columns 78 to 80 on each of six CM cards and CE.
    lines = [("CM" if i < 6 else "CE") + f" Record {i}".ljust(75) + f"{i}YZ" for i in range(7)]
    body = input_bytes(program, [VOLTAGE, "XQ"]).split(b"\n", 1)[1]
    return ("\n".join(lines) + "\n").encode("ascii") + body


def check_comments(study, build, output):
    for program, profile in PROFILES.items():
        path = output / "comments" / program
        sample = comments(program)
        data, _ = driver.prepare(sample, profile)
        if program == "nec":
            path.mkdir(parents=True)
            report = reference.execute((study / "printed").resolve(), path, program, data)
            dialect, layout, width = "fixed-bz", "nec1981", 78
        else:
            report = driver.execute(build, path, profile, sample)
            sun = program == "nec81"
            dialect, layout, width = (
                ("fixed81" if sun else "free"),
                ("nec81" if sun else "nec2d"),
                76,
            )
        candidate = archived_listing(
            "\n".join(records(parse_program(data, dialect), "torch", layout)) + "\n"
        )
        (path / "candidate.out").write_text(candidate, encoding="ascii")
        expected = [
            " " * 25 + line[2 : width + 2] for line in data.decode("ascii").splitlines()[:7]
        ]
        for text in (report, candidate):
            if text.splitlines()[16:23] != expected:
                raise ValueError(f"comment payload differs for {program}")
        comparison = compare_reports(read_report(candidate), read_report(report))
        yield dict(
            program=program,
            payload_width=width,
            rows=len(expected),
            fields=comparison["printed_fields"],
            differences=comparison["different_fields"],
            input_sha256=sha(data),
            reference_hash=listing_hash(report),
            candidate_hash=listing_hash(candidate),
        )


def checked_reference(study, trial, work):
    data = trial.case.data
    if trial.report:
        path = study / trial.report
        folder = path.parent
        report = path.read_text(encoding="ascii")
        if listing_hash(report) != trial.fingerprint:
            raise ValueError(f"reference fingerprint changed in {path}")
    else:
        # Only the fixed, pinned 19 small generic controls take this path.
        if trial.source != "control" or trial.case.family != "control":
            raise ValueError("unexpected new reference input")
        actual, soil = driver.prepare(data, driver.I3)
        if actual != data or soil or len(data.splitlines()) > 25:
            raise ValueError("unexpected control")
        folder = work
        report = reference.execute((study / "printed").resolve(), folder, "nec", data)
        jobs = 1 + sum(line.startswith(b"NX") for line in data.splitlines())
        shape(report, jobs)
    if (folder / "nec.stdin").read_bytes() != data:
        raise ValueError("native input bytes differ")
    if (folder / "nec.stderr").read_bytes() or (folder / "nec.status").read_text().strip() != "0":
        raise ValueError("native job failed")
    return report, folder


def without_storage(text, blocks, setups):
    """Make a second, strictly narrower comparison only after counting omissions."""
    declarations = [tuple(map(int, m)) for m in history.STORAGE.findall(text)]
    timers = len(CPU.findall(text))
    if declarations != ([blocks] if blocks else []) or timers != (setups if blocks else 0):
        raise ValueError("unexpected storage declaration or factor timers")
    return CPU.sub("", history.STORAGE.sub("", text)), timers


def compare(program, original, candidate, folder):
    n = program.executions[0].model.n
    blocks = history.blocks(n)
    history.check_storage(folder, original, n, blocks)
    projected, timers = without_storage(
        original, blocks, sum(e.matrix_setup for e in program.executions)
    )
    got, raw = read_report(candidate), read_report(original)
    if raw.layout == got.layout:
        layout = "matched"
        ref = raw
    elif blocks:
        # A mismatch in any remaining heading or literal field still fails the comparison.
        layout = "missing_storage"
        ref = read_report(projected)
    else:
        raise ValueError("unexpected in-memory report layout")
    errors = compare_reports(got, ref)
    if errors["width_differences"]:
        raise ValueError("different row widths")
    counts = Counter()
    for a, b in zip(got.tables, ref.tables, strict=True):
        counts[b.kind] += len(b.rows)
        if b.kind == "RP":
            counts["changed_total"] += sum(
                u[4] != v[4] for u, v in zip(a.rows, b.rows, strict=True)
            )
    return dict(
        layout=layout,
        storage="disk" if blocks else "memory",
        timers=timers,
        tables=len(ref.tables),
        feeds=counts["feed"],
        directions=counts["RP"],
        changed_total_gains=counts["changed_total"],
        **{k: errors.get(k, "-") for k in MEASUREMENTS},
    )


def run(study, output):
    reference.verify_build(study / "printed")
    output.mkdir(parents=True)
    for trial in trials():
        c = trial.case
        row = dict(
            family=c.family,
            name=c.name,
            input_sha256=sha(c.data),
            source=trial.source,
            reference="guarded" if trial.guard else "completed",
            candidate="not_run",
            note=trial.guard or "-",
            reference_hash="-",
            candidate_hash="-",
            **dict.fromkeys(EXTRA + MEASUREMENTS, "-"),
        )
        if trial.guard:
            yield row
            continue
        work = output / c.family / c.name
        work.mkdir(parents=True)
        original, folder = checked_reference(study, trial, work)
        row["reference_hash"] = listing_hash(original)
        try:
            program = parse_program(c.data, "fixed-bz")
        except Unsupported as error:
            row.update(candidate="Unsupported", note=str(error))
            yield row
            continue
        candidate = archived_listing("\n".join(records(program, "torch", "nec1981")) + "\n")
        (work / "candidate.out").write_text(candidate, encoding="ascii")
        row.update(candidate="completed", candidate_hash=listing_hash(candidate))
        try:
            row.update(compare(program, original, candidate, folder))
        except ValueError as error:
            raise ValueError(f"unclassified difference on {c.family}/{c.name}") from error
        yield row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, required=True)
    parser.add_argument("--build", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    torch.set_num_threads(1)
    rows = list(run(args.study, args.output))
    controls = list(check_comments(args.study, args.build, args.output))
    for name, table in (("results.tsv", rows), ("comments.tsv", controls)):
        dest = args.output / name
        write_tsv(dest, table)
        if args.check and digest(dest) != digest(HERE / name):
            raise ValueError(f"candidate results differ in {name}")
    print(
        "Candidate vs 1981",
        dict(Counter(r["candidate"] for r in rows)),
        dict(Counter(r["layout"] for r in rows)),
    )


if __name__ == "__main__":
    main()
