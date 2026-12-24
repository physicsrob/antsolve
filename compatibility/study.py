"""Compare selected sections from three historical builds to the frozen solver.

Only runs the in-tree wire fixtures and small control programs. No physical
parameter changes, port fitting, dropped requests or constant corrections.
"""

import argparse
from collections import Counter
import csv
import hashlib
import json
from pathlib import Path
import subprocess

from .cases import cases
from .fortran.driver import DX, I3, PROFILES, Guarded, execute
from .fortran.pilot import listing_hash
from .program import DeckError, parse_program
from .reports import compare_reports, read_report
from .writer import archived_listing, records


def _sha(data):
    return hashlib.sha256(data).hexdigest()


def _trace(report):
    def signature(t):
        return f"{t.job}.{t.card_number}.{t.trigger}@{t.frequency_mhz:g}/{t.kind}({len(t.rows)})"

    return " ".join(map(signature, report.tables))


def _status(row, column, reason):
    row[column] = str(reason).strip().splitlines()[0]


def measure(build, output, profile, case, backend):
    directory = output / profile.solver / case.family / case.name
    dialect = profile.style if profile.style == "free" or profile == I3 else "fixed81"
    row = dict(
        profile=profile.solver,
        family=case.family,
        name=case.name,
        dialect=dialect,
        backend=backend,
        original_sha256=_sha(case.data),
        reference="pending",
        candidate="not_run",
        identity="uncompared",
    )
    # The unaltered NEC-81 archive failed in both branches in the first
    # independent replay. Preserve those observations, do not rerun the
    # invalid network path or silently replace the reference binary.
    if profile.solver == "nec81" and (case.family == "network" or case.name == "next_job"):
        row["reference"] = "known_failure"
        row["reference_note"] = (
            "network array bounds"
            if case.family == "network"
            else "NX reopens output with STATUS=NEW"
        )
        return row
    try:
        text = execute(build, directory, profile, case.data, native_capacity=True)
    except Guarded as e:
        row["reference"] = "guarded"
        _status(row, "reference_note", e)
        return row
    except (OSError, subprocess.SubprocessError, ValueError) as e:
        row["reference"] = "error"
        _status(row, "reference_note", e)
        return row

    row["reference"] = "completed"
    data = (directory / "case.nec").read_bytes()
    row["input_sha256"] = _sha(data)
    row["adapted"] = data != case.data
    # Time fields vary. The full hash belongs in the per-run raw directory.
    row["reference_binary"] = _sha((build / profile.solver).read_bytes())
    return compare_pair(row, directory, data, text)


def compare_pair(row, directory, data, reference):
    """Use identical input bytes and retain unsupported, failed and unpaired rows."""
    dialect, backend = row["dialect"], row["backend"]
    layout = "nec81" if row["profile"] == "nec81" else "nec2d"
    if _sha(data) != row["input_sha256"]:
        raise ValueError("unexpected input digest")
    try:
        program = parse_program(data, dialect)
        row.update(
            jobs=program.executions[-1].job,
            actions=len(program.executions),
            setups=sum(e.matrix_setup for e in program.executions),
            solves=sum(e.new_solution for e in program.executions),
        )
        candidate_text = archived_listing("\n".join(records(program, backend, layout)) + "\n")
        content = candidate_text.encode("ascii")
        (directory / "candidate.out").write_bytes(content)
        row["candidate"] = "completed"
        row["candidate_untimed_sha256"] = listing_hash(candidate_text)
        row["reference_untimed_sha256"] = listing_hash(reference)
    except DeckError as e:
        row["candidate"] = type(e).__name__
        _status(row, "candidate_note", e)
        return row
    except (ValueError, ArithmeticError, RuntimeError) as e:
        row["candidate"] = "error"
        _status(row, "candidate_note", e)
        return row
    try:
        ref = read_report(reference)
        row["reference_trace"] = _trace(ref)
        got = read_report(candidate_text)
        row["candidate_trace"] = _trace(got)
        row.update(compare_reports(got, ref))
        row["identity"] = "matched"
        row["printed_values"] = "different" if row["different_fields"] else "equal"
    except ValueError as e:
        row["identity"] = "different"
        _status(row, "identity_note", e)
    return row


def write_table(rows, path):
    names = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, names, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--build", type=Path, default=Path(".build/reference"))
    ap.add_argument("--out", type=Path, required=True, help="new directory for reports and summary")
    ap.add_argument("--backend", choices=("torch", "torch-op", "numpy"), default="torch")
    ap.add_argument("--cases", nargs="+", help="optional subset of names")
    args = ap.parse_args()
    selected = set(args.cases or [])
    if selected:
        unknown = selected - {c.name for c in cases("free")}
        if unknown:
            ap.error(f"unknown cases {sorted(unknown)}")
    if not (args.build / "build.json").exists():
        ap.error("build the Fortran profiles first")
    args.out.mkdir(parents=True, exist_ok=False)
    rows = []
    for profile in (DX, *PROFILES):
        for case in cases(profile.style):
            if selected and case.name not in selected:
                continue
            row = measure(args.build, args.out, profile, case, args.backend)
            rows.append(row)
            if row["identity"] == "different" or "error" in (row["candidate"], row["reference"]):
                print(
                    profile.solver,
                    case.name,
                    {k: v for k, v in row.items() if k.endswith("_note")},
                    flush=True,
                )
        write_table(rows, args.out / "comparison.csv")
    for key in ("reference", "candidate", "identity"):
        print(key, json.dumps(dict(Counter(row[key] for row in rows)), sort_keys=True))
    if any(
        "error" in (row["reference"], row["candidate"]) or row["identity"] == "different"
        for row in rows
    ):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
