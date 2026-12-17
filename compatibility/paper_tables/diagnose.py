"""Two isolated controls for total-gain rounding and matrix storage, using the same decks."""

import argparse
from decimal import Decimal
import os
from pathlib import Path
import re
import subprocess

from compatibility.fortran.build import digest
from compatibility.fortran.pilot import listing_hash
from compatibility.lineage import cards
from compatibility.lineage.replay import write_tsv
from compatibility.models import observations as obs
from compatibility.printed import build, replay
from . import FIELDS, HERE, paper, records
from .compare import JOBS, reports

CONTROL = b"42    FORMAT (1X,F7.2,F9.2,3X,3F8.2,F11.5"
TRACE = b"42    FORMAT (1X,F7.2,F9.2,3X,2F8.2,\n     &F18.11,F11.5"


def compile_trace(printed, native, output):
    source = (printed / "nec.f").read_bytes()
    if source.count(CONTROL) != 1:
        raise ValueError("unexpected radiation pattern format")
    (output / "wide.f").write_bytes(source.replace(CONTROL, TRACE))
    fc, extra = build.compiler_path(native, None, False, None, output, False)
    with (output / "compile.log").open("wb") as log:
        subprocess.run(
            [fc, *build.HOST_FLAGS, *extra, "wide.f", "-o", "wide"],
            cwd=output,
            check=True,
            timeout=180,
            env={**os.environ, "LC_ALL": "C"},
            stdout=log,
            stderr=subprocess.STDOUT,
        )


def extract(ordinary, wide):
    """Verify that the only replaced bytes are total gains and that they round back."""
    restored = []
    readings = []
    for small, big in zip(
        ordinary.splitlines(keepends=True), wide.splitlines(keepends=True), strict=True
    ):
        if (
            len(big) == 131
            and len(small) == 121
            and re.fullmatch(r" *-?[0-9]+\.[0-9]{11}", big[36:54])
        ):
            gain = Decimal(big[36:54])
            restored.append(big[:36] + format(gain, "8.2f") + big[54:])
            readings.append(gain)
        else:
            restored.append(big)
    if listing_hash("".join(restored)) != listing_hash(ordinary):
        raise ValueError("unrelated change in the diagnostic report or failed rounding recovery")
    return readings


def check_storage(reference, left, control, right):
    result = []
    for row, (a, historical), (b, expanded), (c, newer) in zip(
        reference, left, control, right, strict=True
    ):
        if not row.key == a == b == c:
            raise ValueError("unpaired matrix comparison")
        if expanded != newer:
            raise ValueError("the storage control did not reproduce NEC2DX")
        for name, x, y in zip(FIELDS[row.kind], historical, expanded, strict=True):
            if x != y:
                result.append(
                    dict(
                        example=row.example,
                        section=row.section,
                        row=row.row,
                        page=row.page,
                        field=name,
                        disk=x,
                        in_core=y,
                        dx=y,
                    )
                )
    return result


def diagnose(printed, native, guide, lineage, output, check):
    printed = printed.resolve()
    output = output.resolve()
    replay.verify_build(printed)
    output.mkdir(parents=True)
    compile_trace(printed, native, output)
    wide = []
    expanded = []
    for name, jobs, _, deck, _ in cards.guides():
        original = guide / "runs" / "nec" / name / "nec.stdout"
        for program, library in (("wide", output), ("nec-in-core", printed)):
            work = output / program.replace("wide", "trace") / name
            work.mkdir(parents=True)
            if name == "guide10":
                replay.execute(printed, work, "somnec", replay.SOIL)
            report = replay.execute(library, work, program, deck)
            obs.shape(report, jobs)
            if program == "wide":
                replay.verify_files(name, work, report)
                wide.extend(extract(original.read_text(encoding="ascii"), report))
            else:
                if replay.MATRIX.search(report):
                    raise ValueError("control still uses disk matrix")
                for example, part in zip(JOBS[name], obs.NX.split(report), strict=True):
                    expanded.extend(records(part, example))
    reference = paper()
    ordinary = list(reports(guide, "nec"))
    changed = check_storage(reference, ordinary, expanded, reports(lineage, "nec2dx-bz"))
    roundings = []
    patterns = [
        (r, s) for r, (_, s) in zip(reference, ordinary, strict=True) if r.kind == "pattern"
    ]
    for (row, values), number in zip(patterns, wide, strict=True):
        a = Decimal(row.values[4])
        b = Decimal(values[4])
        if a != b:
            if abs(a - b) != Decimal(".01"):
                raise ValueError("gain change exceeds one count")
            distance = abs(number - (a + b) / 2)
            roundings.append(
                dict(
                    example=row.example,
                    section=row.section,
                    row=row.row,
                    page=row.page,
                    theta=values[0],
                    phi=values[1],
                    guide_dB=a,
                    hosted_dB=b,
                    wider_dB=number,
                    midpoint_distance_dB=distance,
                )
            )
    print(
        f"{len(changed)} of {sum(len(r.values) for r in reference)} hosted fields changed with storage, all match NEC2DX in core"
    )
    print(f"{len(wide)} widened gains, {len(roundings)} mismatched two-decimal readings")
    for name, data in (("storage", changed), ("rounding", roundings)):
        file = output / (name + ".tsv")
        if data:
            write_tsv(file, data)
        else:
            file.touch()
        if check and digest(file) != digest(HERE / "evidence" / file.name):
            raise ValueError(f"{file} changed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("printed", "build", "guide", "lineage", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    diagnose(args.printed, args.build, args.guide, args.lineage, args.output, args.check)


if __name__ == "__main__":
    main()
