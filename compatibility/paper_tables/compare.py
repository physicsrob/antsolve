"""Compare three complete sets of hosted guide listings to the scoreable scan fields."""

import argparse
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

from compatibility.fortran.build import digest, sha
from compatibility.lineage import cards
from compatibility.lineage.replay import write_tsv
from compatibility.models import observations as obs
from . import FIELDS, HERE, paper, records, value

# Example 10 is two jobs. Its first job writes the saved Green's function.
JOBS = {
    "guide01-04": (1, 2, 3, 4),
    "guide05": (5,),
    "guide06": (6,),
    "guide07-08": (7, 8),
    "guide09": (9,),
    "guide10": (10, 10),
}
PROGRAMS = ("nec", "nec2dx-bz", "nec2d-bz")


def reports(base, program):
    for name, jobs, _, deck, _ in cards.guides():
        folder = base / "runs" / program / name
        inp, out = ("nec.stdin", "nec.stdout") if program == "nec" else ("case.nec", "case.out")
        if (folder / inp).read_bytes() != deck:
            raise ValueError(f"unexpected input for {program} {name}")
        report = (folder / out).read_text(encoding="ascii")
        obs.shape(report, jobs)
        for example, part in zip(JOBS[name], obs.NX.split(report), strict=True):
            yield from records(part, example)


def delta(want, got):
    if Decimal("-999.99") in (want, got):
        return "null"
    return str(got - want)


def compare(program, reference, rows):
    counts = defaultdict(Counter)
    different = []
    gains = []
    scored = []
    for row, (key, values) in zip(reference, rows, strict=True):
        if key != row.key:
            raise ValueError(f"mismatched report identity {key} vs {row.key}")
        kind = row.kind
        for name, original, actual in zip(FIELDS[kind], row.values, values, strict=True):
            totals = counts[kind, name]
            got = value(kind, name, actual)
            if original == "?":
                totals["unknown"] += 1
                continue
            want = value(kind, name, original)
            totals["compared"] += 1
            scored.append(f"{key} {name} {actual}\n")
            if want == got:
                continue
            totals["different"] += 1
            item = dict(
                program=program,
                example=row.example,
                section=row.section,
                kind=kind,
                row=row.row,
                page=row.page,
                scan_y=row.scan_y,
                field=name,
                guide=original,
                hosted=actual,
            )
            different.append(item)
            if name == "total_dB":
                gains.append(
                    dict(**item, theta=values[0], phi=values[1], delta_dB=delta(want, got))
                )
    summary = [
        dict(
            program=program,
            kind=kind,
            field=name,
            unknown=c["unknown"],
            compared=c["compared"],
            different=c["different"],
        )
        for (kind, name), c in counts.items()
    ]
    return summary, different, gains, sha("".join(scored).encode("ascii"))


def run(guide, lineage, output, check):
    reference = paper()
    summary = []
    differences = []
    gains = []
    totals = []
    for program in PROGRAMS:
        rows = reports(guide if program == "nec" else lineage, program)
        fields, deltas, patterns, fingerprint = compare(program, reference, rows)
        count = sum(r["compared"] for r in fields)
        total = sum(1 for r in reference if r.kind == "pattern")
        finite = [abs(Decimal(r["delta_dB"])) for r in patterns if r["delta_dB"] != "null"]
        worst = max(finite, default=Decimal(0))
        nulls = len(patterns) - len(finite)
        print(
            f"{program}  {count-len(deltas)}/{count} fields, {total-len(patterns)}/{total} total gains, {nulls} null changes, max |finite gain difference| {worst} dB"
        )
        summary.extend(fields)
        differences.extend(deltas)
        gains.extend(patterns)
        totals.append(
            dict(
                program=program,
                compared=count,
                different=len(deltas),
                total_gains=total,
                gain_differences=len(patterns),
                null_changes=nulls,
                max_finite_delta_dB=worst,
                fields_sha256=fingerprint,
            )
        )
    output.mkdir(parents=True)
    for name, data in (
        ("fields", summary),
        ("totals", totals),
        ("gains", gains),
        ("differences", differences),
    ):
        path = output / (name + ".tsv")
        if data:
            write_tsv(path, data)
        else:
            path.touch()
        if (
            check
            and name != "differences"
            and digest(path) != digest(HERE / "evidence" / path.name)
        ):
            raise ValueError(f"{path} differs from the recorded results")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--guide", type=Path, required=True, help="Output directory from printed.replay"
    )
    parser.add_argument(
        "--lineage", type=Path, required=True, help="Output directory from lineage.replay"
    )
    parser.add_argument("--output", type=Path, required=True, help="Fresh directory")
    parser.add_argument(
        "--check", action="store_true", help="Verify reproduction of the recorded differences"
    )
    args = parser.parse_args()
    run(args.guide, args.lineage, args.output, args.check)


if __name__ == "__main__":
    main()
