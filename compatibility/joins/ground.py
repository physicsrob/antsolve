"""Check interior ground contacts and horizon clipping on two small public wire shapes."""

import argparse
import json
from pathlib import Path
import re

from ..contracts.probes import record
from ..fortran import driver
from ..fortran.build import digest, sha
from ..fortran.pilot import listing_hash
from ..lineage.replay import write_tsv
from ..printed import replay as printed_run
from . import HERE

PROFILES = {"nec": driver.I3, "nec2dx": driver.DX}
ARCHIVE = HERE / "ground.tsv"
PINS = {
    "nec": "bc95cdce598b65952d195508b2a1820f76bb0ea7da6036ddd60600c37df21a71",
    "nec2dx": "d89700caf544125abe9965b45a4a281ea872a7715fcb8d89efdcc268b1be0c74",
}


def decks(program):
    fixed = program == "nec"

    def deck(wire, segment, request, frequency):
        lines = ["CE Ground boundary"]
        for line in (
            wire,
            "GE 1",
            "GN 1",
            f"FR 0 1 0 0 {frequency}",
            f"EX 0 1 {segment} 0 1",
            request,
            "EN",
        ):
            text = record(line, fixed)
            if fixed and text[:2] in ("GW", "GE"):
                text = text[:2] + text[3:]
            lines.append(text)
        return ("\n".join(lines) + "\n").encode("ascii")

    for label, height in (("touch", ".002"), ("clear", ".006")):
        for order, feed in (("up", 1), ("down", 5)):
            a, b = "0 0 0", f"5 0 {height}"
            if feed == 5:
                a, b = b, a
            yield f"{label}_{order}", deck(f"GW 1 5 {a} {b} .00005", feed, "XQ", "15")
    # The 11-segment monopole from benchmarks, with a cut at the clipping boundary.
    for label, start, step, planes in (
        ("inside", "89.97999", ".01", 1),
        ("edge", "89.98", ".01", 1),
        ("outside", "89.98001", ".01", 1),
        ("two_planes", "89.98", ".01", 2),
        ("reverse", "90.04", "-.01", 1),
    ):
        request = f"RP 0 4 {planes} 0 {start} 0 {step} 90"
        yield label, deck("GW 1 11 0 0 0 0 0 .25 .001", 1, request, "299.792458")


def compare(data, program, name, report):
    from ..program import Unsupported, parse_program
    from ..reports import read_report
    from .replay import ERRORS

    dialect = "fixed-bz" if program == "nec" else "free"
    failure = re.fullmatch(ERRORS["in_plane"], report.splitlines()[-1].strip())
    if failure:
        if name not in ("touch_up", "touch_down") or "FILL=" in report or "RUN TIME =" in report:
            raise ValueError("unexpected geometry stop")
        try:
            parse_program(data, dialect)
        except Unsupported as error:
            if "interior segment" not in str(error):
                raise
        else:
            raise ValueError("accepted wire rejected by the native program")
        return "in_plane/" + failure[1], "declined", "-"
    (execution,) = parse_program(data, dialect).executions
    tables = read_report(report).tables
    if [t.kind for t in tables] != ["segment", "frequency", "feed", "current", "power"] + [
        g.kind for g in execution.requests
    ]:
        raise ValueError("unexpected sections")
    (feed,) = tables[2].rows
    if feed[:2] != execution.feeds[0]:
        raise ValueError("wrong source")
    actual = [row[:2] for t in tables if t.kind == "RP" for row in t.rows]
    expected = [(round(t, 2), round(p, 2)) for g in execution.requests for t, p in g.samples()]
    if actual != expected:
        raise ValueError(f"{name} expected {expected}, got {actual}")
    return "complete", "planned", " ".join(f"{a:.2f},{b:.2f}" for a, b in actual) or "-"


def replay(printed, build, output, check):
    printed_run.verify_build(printed)
    output.mkdir(parents=True)
    results = []
    for program, profile in PROFILES.items():
        base = printed if program == "nec" else build
        manifest = (base / "build.json").read_bytes()
        archive = HERE.parent / ("printed" if program == "nec" else "fortran") / "build.json"
        binary = (base / program).resolve()
        if (
            manifest != archive.read_bytes()
            or digest(binary) != json.loads(manifest)["executables"][program]["sha256"]
        ):
            raise ValueError(f"unrecognized {program} build")
        jobs = list(decks(program))
        if sha(b"".join(data for _, data in jobs)) != PINS[program]:
            raise ValueError("review changed ground probes")
        for name, data in jobs:
            if driver.prepare(data, profile) != (data, None):
                raise ValueError("unexpected deck adaptation")
            path = output / program / name
            path.mkdir(parents=True)
            (path / "case.nec").write_bytes(data)
            driver.invoke(binary, data if program == "nec" else driver.INPUT, path, timeout=5)
            if (path / f"{program}.stderr").read_bytes():
                raise ValueError("unexpected stderr")
            report = (path / ("nec.stdout" if program == "nec" else "case.out")).read_text("ascii")
            native, plan, angles = compare(data, program, name, report)
            results.append(
                dict(
                    program=program,
                    case=name,
                    native=native,
                    candidate=plan,
                    angles=angles,
                    input_sha256=sha(data),
                    listing_sha256=listing_hash(report),
                )
            )
    result = output / ARCHIVE.name
    write_tsv(result, results)
    if check and result.read_bytes() != ARCHIVE.read_bytes():
        raise ValueError("ground boundary controls changed")
    print(result)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    for option in ("printed", "build", "output"):
        cli.add_argument("--" + option, type=Path, required=True)
    cli.add_argument("--check", action="store_true")
    replay(**vars(cli.parse_args()))
