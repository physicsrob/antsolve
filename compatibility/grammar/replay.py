"""Run only the audited single-wire reader probes against isolated native executables."""

import argparse
from collections import Counter
import csv
import json
from pathlib import Path
import re
import subprocess

from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from experiments.check_reports import input_rows

from . import PROFILES, trials

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE / "results.tsv"
ECHO = re.compile(r"(?m)^ \*{5} DATA CARD NO\.\s*(\d+) +([A-Za-z]{2}) +(.+)$")
TRAILER = re.compile(r"(?m)^ RUN TIME = +\d+\.\d+\s*\Z")
DIAGNOSTICS = {
    "real-1": "INVALID NUMBER AT REAL POSITION 1",
    "integer-3": "INVALID NUMBER AT INTEGER POSITION 3",
    "floating-read": "Bad value during floating point read",
    "comment-label": "INCORRECT LABEL FOR A COMMENT CARD",
    "geometry-label": "GEOMETRY DATA CARD ERROR",
    "control-label": "FAULTY DATA CARD LABEL AFTER GEOMETRY SECTION",
}


def programs(build, lineage, check):
    """Require the exact binaries recorded in both parent manifests."""
    base = build / "build.json"
    fixed = lineage / "evidence/build.json"
    if check:
        if base.read_bytes() != (HERE.parent / "fortran/build.json").read_bytes():
            raise ValueError("Fortran build differs from archive")
        if fixed.read_bytes() != (HERE.parent / "lineage/evidence/build.json").read_bytes():
            raise ValueError("fixed readers differ from archive")
    readers = json.loads(fixed.read_bytes())
    if readers["parent_build_sha256"] != digest(base):
        raise ValueError("fixed readers have a different parent build")
    manifest = json.loads(base.read_bytes())["executables"]
    result = {}
    for name in PROFILES:
        if name in readers["readers"]:
            path = lineage / "build" / name / name
            expected = readers["readers"][name]["binary_sha256"]
        else:
            path = build / name
            expected = manifest[name]["sha256"]
        if digest(path) != expected:
            raise ValueError(f"unexpected executable hash for {name}")
        result[name] = path
    return result


def interpret(status, report, stdout, stderr):
    """Collect the echo and voltage separately, even when the reader stops early."""
    echoes = ECHO.findall(report)
    en = any(code == "EN" for _, code, _ in echoes)
    trailer = bool(TRAILER.search(report))
    feeds = list(input_rows(report))
    sources = {"report": report, "stdout": stdout, "stderr": stderr}
    errors = [
        (key, channel)
        for channel, text in sources.items()
        for key, marker in DIAGNOSTICS.items()
        if marker in text
    ]
    complete = bool(en and trailer and len(feeds) == 1 and status == 0)
    if complete:
        sequence = [(number, code) for number, code, _ in echoes]
        if errors or stderr.strip() or sequence != [("1", "EX"), ("2", "XQ"), ("3", "EN")]:
            raise ValueError("unexpected diagnostic or control sequence")
    elif en or trailer or feeds or len(errors) != 1:
        raise ValueError("unclassified stop or incomplete report")
    error, channel = errors[0] if errors else ("-", "-")
    result = dict(
        status=status,
        diagnostic=error,
        channel=channel,
        stop_card_error=int("STOP CARD ERROR" in stderr),
        en=int(en),
        trailer=int(trailer),
        echo="-",
        f1="-",
        f2="-",
        tag="-",
        v_real="-",
        v_imag="-",
    )
    if echoes:
        number, command, text = echoes[0]
        fields = text.split()
        if number != "1" or command.upper() != "EX" or fields[:4] != ["0", "0", "4", "0"]:
            raise ValueError("unexpected excitation card")
        if len(fields) != 10 or any(float(n) for n in fields[6:]):
            raise ValueError("unexpected auxiliary excitation fields")
        result.update(echo=command, f1=float(fields[4]), f2=float(fields[5]))
    if complete:
        tag, segment, v, *_ = feeds[0]
        if segment != 4 or "TOTAL SEGMENTS USED=    7" not in report:
            raise ValueError("expected center segment of seven")
        spec = next(line for line in report.splitlines() if line.startswith("     1 "))
        geometry = tuple(map(float, spec.split()))
        if geometry != (1, 0, 0, -0.25, 0, 0, 0.25, 0.001, 7, 1, 7, tag):
            raise ValueError("unexpected wire geometry")
        result.update(tag=tag, v_real=v.real, v_imag=v.imag)
    return result


def run(exe, name, deck, output):
    path = output / exe.name / name
    path.mkdir(parents=True)
    (path / "case.nec").write_bytes(deck)
    status = 0
    try:
        driver.invoke(exe, driver.INPUT, path, timeout=5)
    except subprocess.CalledProcessError as error:
        status = error.returncode
    report, stdout, stderr = (
        (path / file).read_text(encoding="ascii")
        for file in ("case.out", f"{exe.name}.stdout", f"{exe.name}.stderr")
    )
    row = dict(profile=exe.name, name=name)
    row.update(interpret(status, report, stdout, stderr))
    row.update(input_sha256=sha(deck), listing_sha256=listing_hash(report))
    return row


def replay(build, lineage, output, check=False):
    exes = programs(build.resolve(), lineage.resolve(), check)
    output.mkdir(parents=True)
    metadata = {profile: digest(path) for profile, path in exes.items()}
    (output / "executables.json").write_text(json.dumps(metadata, indent=2) + "\n")
    rows = [
        run(exe, name, deck, output)
        for profile, exe in exes.items()
        for name, deck in trials(profile)
    ]
    results = output / "results.tsv"
    with results.open("w", encoding="ascii", newline="") as stream:
        writer = csv.DictWriter(stream, list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    if check and results.read_bytes() != ARCHIVE.read_bytes():
        raise ValueError(f"archived reader results differ from {results}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--lineage", type=Path, default=Path(".build/lineage"))
    parser.add_argument("--output", type=Path, default=Path(".build/grammar"))
    parser.add_argument("--check", action="store_true", help="compare to archived GNU results")
    args = parser.parse_args()
    rows = replay(args.build, args.lineage, args.output, args.check)
    for profile in PROFILES:
        selected = [r for r in rows if r["profile"] == profile]
        counts = Counter(r["diagnostic"] for r in selected)
        print(profile, counts.pop("-"), "of", len(selected), "complete", dict(counts))


if __name__ == "__main__":
    main()
