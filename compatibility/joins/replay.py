"""Compare wire contacts, ground behavior and junction order on two fixed readers."""

import argparse
from collections import Counter
import json
from pathlib import Path
import re

from compatibility import geometry, program, reports
from compatibility.changes.replay import binaries
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.historical.replay import body, check_storage
from compatibility.lineage.replay import write_tsv
from compatibility.models import observations
from compatibility.printed.replay import verify_build
from experiments.reference.models import Model

from . import HERE, cases

ERRORS = {
    "below": r"GEOMETRY DATA ERROR-- SEGMENT +(\d+) EXTENDS BELOW GROUND",
    "in_plane": r"GEOMETRY DATA ERROR--SEGMENT +(\d+) LIES IN GROUND PLANE\.",
    "connection": r"CONNECT - SEGMENT CONNECTION ERROR FOR SEGMENT +(\d+)",
}
TOTAL = re.compile(
    r"TOTAL SEGMENTS USED= +(\d+) +NO\. SEG\. IN A SYMMETRIC CELL= +(\d+) +SYMMETRY FLAG= +(\d+)"
)
SEGMENTS = "- - - - SEGMENTATION DATA - - - -"
JUNCTION = "JUNCTION    SEGMENTS  (- FOR END 1, + FOR END 2)"


def candidate(case, data, segments):
    """Read the same bytes. Stop at GE on geometry-only fixtures."""
    try:
        if case.drive:
            (execution,) = program.parse_program(data, "fixed-bz").executions
            model = execution.model
        else:
            job = program._Job(1)
            for i, raw in enumerate(data.decode("ascii").splitlines(), 1):
                card = program._card(i, raw, "fixed-bz")
                list(job.accept(card))
                if card.code == "GE":
                    break
            if job.phase != "control":
                raise ValueError("missing candidate GE")
            # Ground validation is deferred to an execution trigger.
            if case.ge:
                return "prefix-only"
            model = Model(tuple(job.wires), ())
    except program.DeckError as e:
        return f"{type(e).__name__}/{e.code}"
    ends, _ = geometry.endpoints(model)
    observed = tuple((r["before"], r["after"]) for r in segments)
    proposed = tuple((ends[i, -1], ends[i, 1]) for i in range(model.n))
    if proposed != observed:
        raise ValueError("candidate continuation mismatch")
    return "plan-links" if case.drive else "prefix-links"


def read(case, text):
    """Require the exact expected STOP or a complete listing for each hand-built case."""
    lines = text.splitlines()
    status = "solved" if case.drive else "geometry"
    for key, pattern in ERRORS.items():
        if match := re.fullmatch(pattern, lines[-1].strip()):
            status = key + "/" + match[1]
    if (status if "/" in status else "-") != case.error:
        raise ValueError("unexpected termination")
    banner = text.count("GROUND PLANE SPECIFIED.")
    image = text.count(
        "WHERE WIRE ENDS TOUCH GROUND, CURRENT WILL BE INTERPOLATED TO IMAGE IN GROUND PLANE."
    )
    if (banner, image) != (int(case.ge != 0), int(case.ge == 1)):
        raise ValueError("ground notice mismatch")
    echoes = [m[2] for line in lines if (m := reports.ECHO.fullmatch(line))]
    expected = ["GN", "FR", "EX", "XQ", "EN"] if case.drive else ["EN"]
    if echoes != (expected if case.error == "-" else []):
        raise ValueError("control sequence mismatch")
    if text.count("FILL=") != bool(case.drive):
        raise ValueError("unexpected matrix fill")
    totals = TOTAL.findall(text)
    n = cell = symmetry = "-"
    if case.error in ("-", "connection/0"):
        ((n, cell, symmetry),) = totals
        if int(n) != case.n or not 1 <= int(cell) <= case.n or case.n % int(cell):
            raise ValueError("invalid segment count")
    elif totals:
        raise ValueError("unexpected partition")
    spec = [s for s in lines if len(s) == 114 and s[:6].strip().isdigit()]
    if len(spec) != len(case.wires):
        raise ValueError("wire echoes missing")
    row = dict(
        case=case.name,
        ge=case.ge,
        outcome=status,
        ground_notice=banner,
        interpolation=image,
        segments=n,
        cell=cell,
        symmetry=symmetry,
        links="-",
        junction="-",
        drive=case.drive or "-",
        R_ohm="-",
        X_ohm="-",
        wire_echo_sha256=sha("\n".join(spec).encode()),
    )
    if case.error != "-":
        if SEGMENTS in text or "RUN TIME =" in text:
            raise ValueError("unexpected data after STOP")
        return row, []
    if observations.shape(text, 1) != f"{case.n}/0":
        raise ValueError("missing EN or trailer")
    headers = [s.strip() for s in lines]
    record = headers[headers.index(JUNCTION) + 1]
    if record != "NONE":
        ordinal, *ends = map(int, record.split())
        if ordinal != 1 or len(ends) < 3 or not all(1 <= abs(i) <= case.n for i in ends):
            raise ValueError("invalid junction")
        row["junction"] = " ".join(map(str, ends))
    _, table, _, _ = reports._table(lines, headers.index(SEGMENTS) + 1, "segment", list(lines))
    if len(table) != case.n:
        raise ValueError("truncated segments")
    currents = [None] * case.n
    if case.drive:
        parsed = reports.read_report(text)
        if [t.kind for t in parsed.tables] != ["segment", "frequency", "feed", "current", "power"]:
            raise ValueError("unexpected solution sections")
        (feed,) = parsed.tables[2].rows
        if (
            feed[:4] != (1, case.drive, 1, 0)
            or parsed.tables[2].frequency_mhz != 15
            or "PERFECT GROUND" not in text
        ):
            raise ValueError("unexpected drive or ground")
        currents = parsed.tables[3].rows
        row.update(R_ohm=feed[6], X_ohm=feed[7])
    records = []
    for i, (s, current) in enumerate(zip(table, currents, strict=True), 1):
        index, x, y, z, length, alpha, beta, radius, a, j, b, tag = s
        if index != i or j != i or max(abs(a), abs(b)) > case.n or length <= 0 or radius != 0.002:
            raise ValueError("invalid segment row")
        if current and current[:2] != (i, tag):
            raise ValueError("current identity mismatch")
        records.append(
            dict(
                case=case.name,
                segment=i,
                tag=tag,
                before=a,
                after=b,
                x=x,
                y=y,
                z=z,
                length=length,
                alpha=alpha,
                beta=beta,
                current_re=current[6] if current else "-",
                current_im=current[7] if current else "-",
            )
        )
    row["links"] = " ".join(f"{s['before']},{s['after']}" for s in records)
    return row, records


def run(output, exe, case, deck):
    folder = output / "runs" / case.name / exe.name
    folder.mkdir(parents=True)
    (folder / "case.nec").write_bytes(deck)
    old = exe.name == "nec"
    driver.invoke(exe, deck if old else driver.INPUT, folder, timeout=5)
    if (folder / f"{exe.name}.stderr").read_bytes():
        raise ValueError("unexpected stderr")
    report = (folder / ("nec.stdout" if old else "case.out")).read_text(encoding="ascii")
    check_storage(folder, report, case.n, ())
    return body(report), read(case, report)


def replay(printed, control, output, check):
    verify_build(printed)
    programs = binaries(printed, control)
    jobs = [(case, case.deck()) for case in cases()]
    for case, data in jobs:
        if case.name.startswith("edge-") and (HERE / (case.name + ".nec")).read_bytes() != data:
            raise ValueError("example changed")
    output.mkdir(parents=True)
    hashes = {p.name: digest(p) for p in programs}
    (output / "programs.json").write_text(json.dumps(hashes, indent=2) + "\n")
    results = []
    segments = []
    for case, data in jobs:
        a, b = (run(output, p, case, data) for p in programs)
        if a != b:
            raise ValueError(f"native listings diverged on {case.name}")
        listing, (summary, rows) = a
        summary.update(
            candidate=candidate(case, data, rows),
            input_sha256=sha(data),
            body_sha256=sha(listing.encode()),
        )
        results.append(summary)
        segments.extend(rows)
    for name, rows in (("results", results), ("segments", segments)):
        dest = output / (name + ".tsv")
        write_tsv(dest, rows)
        if check and digest(dest) != digest(HERE / dest.name):
            raise ValueError(f"{name} changed")
    print(
        len(results),
        "pairs",
        len(segments),
        "segments",
        dict(Counter(r["outcome"] for r in results)),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("printed", "control", "output"):
        parser.add_argument("--" + name, type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    replay(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
