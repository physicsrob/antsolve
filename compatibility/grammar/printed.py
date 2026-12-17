"""Replay fixed lexical probes on the 1981 reconstruction and restored NEC2DX BZ."""

import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess

from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from compatibility.lineage.replay import write_tsv
from . import trials
from .replay import HERE, interpret, run

PROFILES = ("nec", "nec2dx-bz")
EVIDENCE = HERE / "printed.tsv"
PIN = "9c4b4c1f0dc9c71efb98b46093e8b1c7578c628c2e96ed0104d7a37d663ed052"


def decks():
    """Add the missing case combinations for CM and CE to the existing BZ trials."""
    original = list(trials("nec2dx-bz"))
    point = dict(original)["point"]
    extra = [
        ("first_CE", b"cE" + point[2:]),
        ("second_CE", b"Ce" + point[2:]),
        ("upper_CM", b"CM MiXeD title\n" + point),
        ("first_CM", b"cM MiXeD title\n" + point),
        ("second_CM", b"Cm MiXeD title\n" + point),
        ("lower_CM", b"cm MiXeD title\n" + point),
    ]
    cases = original + extra
    if sha(b"".join(name.encode("ascii") + b"\0" + data for name, data in cases)) != PIN:
        raise ValueError("review changed fixed lexical tests")
    return cases


def binaries(printed, control):
    """Check both binaries against the repository pins before invoking either."""
    baseline = json.loads((HERE.parent / "printed/build.json").read_bytes())
    restored = json.loads((HERE.parent / "lineage/evidence/build.json").read_bytes())
    programs = (printed.resolve() / "nec", control.resolve())
    pins = (
        baseline["executables"]["nec"]["sha256"],
        restored["readers"]["nec2dx-bz"]["binary_sha256"],
    )
    for name, path, pin in zip(PROFILES, programs, pins, strict=True):
        if path.name != name or digest(path) != pin:
            raise ValueError(f"unexpected executable {name}")
    return programs


def original(exe, name, deck, output):
    """The 1981 listing goes to stdout. Do not count it twice as a diagnostic."""
    path = output / exe.name / name
    path.mkdir(parents=True)
    status = 0
    try:
        driver.invoke(exe, deck, path, timeout=5)
    except subprocess.CalledProcessError as error:
        status = error.returncode
    report = (path / "nec.stdout").read_text(encoding="ascii")
    stderr = (path / "nec.stderr").read_text(encoding="ascii")
    row = dict(profile=exe.name, name=name)
    row.update(interpret(status, report, "", stderr))
    row.update(input_sha256=sha(deck), listing_sha256=listing_hash(report))
    return row


def replay(printed, control, output, check=False):
    cases = decks()
    nec, bz = binaries(printed, control)
    output.mkdir(parents=True)
    rows = [original(nec, name, data, output) for name, data in cases]
    rows.extend(run(bz, name, data, output) for name, data in cases)
    results = output / EVIDENCE.name
    write_tsv(results, rows)
    if check and results.read_bytes() != EVIDENCE.read_bytes():
        raise ValueError(f"fixed lexical evidence differs in {results}")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--printed", type=Path, required=True)
    parser.add_argument("--control", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    rows = replay(args.printed, args.control, args.output, args.check)
    for profile in PROFILES:
        counts = Counter(r["diagnostic"] for r in rows if r["profile"] == profile)
        print(profile, counts.pop("-"), "complete", dict(counts))


if __name__ == "__main__":
    main()
