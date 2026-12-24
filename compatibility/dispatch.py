"""Compare the optional CPU operator and NumPy to the default Torch report.

Replay the exact canonical paired inputs. Record actual operator calls. This
is a comparison of three paths through the frozen solver and is separate
from comparisons to the historical Fortran reference.
"""

import argparse
from collections import Counter
from pathlib import Path
from unittest.mock import patch
import numpy as np

from experiments.tensor import torch_op
from .fortran.build import sha
from .fortran.pilot import listing_hash
from .program import parse_program
from .reports import compare_reports, read_report
from .scorecard import ARCHIVE, index
from .study import write_table
from .writer import archived_listing, records


def samples(paired):
    for suite in ("study", "public"):
        path = Path(suite) / "comparison.csv"
        rows = index(ARCHIVE / path)
        for key, row in rows.items():
            profile, family, name = key
            if (
                profile != "nec2dx"
                or (suite == "public" and family != "dx")
                or row["identity"] != "matched"
            ):
                continue
            folder = paired.joinpath(suite, *key)
            data = (folder / "case.nec").read_bytes()
            baseline = (folder / "candidate.out").read_text("ascii")
            if (
                sha(data) != row["input_sha256"]
                or listing_hash(baseline) != row["candidate_untimed_sha256"]
            ):
                raise ValueError(f"stale input or Torch report for {key}")
            yield row, parse_program(data, "free"), read_report(baseline)


def difference_columns(got, reference):
    """Count *all* changes in each column, including exact and near nulls."""
    rp = (
        "theta",
        "phi",
        "gain1",
        "gain2",
        "total",
        "axial",
        "tilt",
        "sense",
        "Etheta",
        "phase_theta",
        "Ephi",
        "phase_phi",
    )
    counts = Counter()
    for a, b in zip(got.tables, reference.tables, strict=True):
        changed = np.count_nonzero(np.asarray(a.rows) != np.asarray(b.rows), axis=0)
        for i, n in enumerate(changed):
            if n:
                key = rp[i] if a.kind == "RP" else str(i + 1)
                counts[a.kind + "." + key] += int(n)
    return counts


def compare(row, program, reference, backend):
    with patch.object(torch_op, "wire_fill", wraps=torch_op.wire_fill) as calls:
        text = archived_listing("\n".join(records(program, backend, "nec2d")) + "\n")
        invoked = calls.call_count
    expected = (
        sum(
            e.matrix_setup and e.kh == 1 and e.model.ground == -1 and not e.model.ek
            for e in program.executions
        )
        if backend == "torch-op"
        else 0
    )
    if invoked != expected:
        raise ValueError(f"unexpected operator dispatch for {row['name']}")
    report = read_report(text)
    errors = compare_reports(report, reference)
    changes = difference_columns(report, reference)
    if sum(changes.values()) != errors["different_fields"]:
        raise ValueError("column and total difference counts disagree")
    return dict(
        family=row["family"],
        name=row["name"],
        backend=backend,
        setups=row["setups"],
        operator_calls=invoked,
        input_sha256=row["input_sha256"],
        torch_sha256=row["candidate_untimed_sha256"],
        alternate_sha256=listing_hash(text),
        differences_by_column=" ".join(f"{k}={v}" for k, v in sorted(changes.items())),
        **{
            k: errors[k]
            for k in (
                "printed_fields",
                "different_fields",
                "max_port_ohm",
                "current_rel",
                "RP_field_rel",
                "gain_db",
            )
            if k in errors
        },
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "paired", type=Path, help="original replay directory with study and public subdirectories"
    )
    parser.add_argument("--out", required=True, type=Path, help="new summary CSV")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.out.exists():
        parser.error("choose a new summary path")
    rows = [
        compare(row, p, ref, b)
        for row, p, ref in samples(args.paired)
        for b in ("torch-op", "numpy")
    ]
    write_table(rows, args.out)
    for backend in ("torch-op", "numpy"):
        subset = [r for r in rows if r["backend"] == backend]
        print(
            backend,
            len(subset),
            "reports,",
            sum(r["operator_calls"] for r in subset),
            "operator calls,",
            sum(int(r["setups"]) for r in subset),
            "matrix builds",
        )
        print(
            sum(r["different_fields"] == 0 for r in subset),
            "equal decoded reports,",
            sum(r["max_port_ohm"] == 0 for r in subset),
            "with all printed impedances equal",
        )
    if (
        args.check
        and args.out.read_bytes() != Path(__file__).with_name("dispatch.csv").read_bytes()
    ):
        raise SystemExit("backend results differ from the recorded host")


if __name__ == "__main__":
    main()
