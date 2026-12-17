"""Check historical reference-impedance controls and optional xnec2c source archives."""

import argparse
from pathlib import Path
import re
import tarfile

from compatibility.changes.replay import binaries
from compatibility.fortran import driver
from compatibility.fortran.build import sha, digest
from compatibility.fortran.pilot import listing_hash
from compatibility.lineage.replay import write_tsv
from compatibility.models import observations as obs
from experiments.check_reports import input_rows
from . import CASES, deck

HERE = Path(__file__).resolve().parent
TARBALLS = {
    "4.4.12": "1afc7ea55bb6077679c33025b055543ac24094aa67d326cdc6f4744660614133",
    "4.4.17": "1283799be624e6e722681196c8a68bdc3b39cb36667b352192c7695c44abd0e6",
}


def audit(archives):
    """Read four public source members per version. Never open examples or run xnec2c."""
    for version, expected in TARBALLS.items():
        path = archives / f"xnec2c_{version}.orig.tar.xz"
        if digest(path) != expected:
            raise ValueError(f"wrong xnec2c source for {version}")
        names = ("input.h", "input.c", "main.c", "measurements.c")
        with tarfile.open(path, "r:xz") as archive:
            header, source, main, measurements = (
                archive.extractfile(f"xnec2c-{version}/src/{name}").read().decode("utf8")
                for name in names
            )
        table = header.split("#define COMMANDS", 1)[1].split("\n\n", 1)[0]
        commands = re.findall(r'"([A-Z0-9]{2})"', table)
        if (len(commands), commands[-1], "Z0" in commands) != (20, "ZO", False):
            raise ValueError("unexpected command spellings")

        def line(text, fragment):
            (number,) = (n for n, s in enumerate(text.splitlines(), 1) if fragment in s)
            return number

        yield dict(
            version=version,
            letter="ZO" in commands,
            digit="Z0" in commands,
            table=line(source, "atst[NUM_CMNDS] = { COMMANDS }"),
            compare=line(source, "strncmp( ain, atst[ain_num], 2)"),
            dispatch=line(source, "case ZO:"),
            store=line(source, "calc_data.zo = (double)itmp1"),
            default50=line(main, "calc_data.zo = 50.0"),
            reflection=line(measurements, "double gamma = sqrt( (zrmro2 + zimag2)"),
            archive_sha256=expected,
        )


def observe(report, case):
    code = CASES[case]
    errors = report.count("FAULTY DATA CARD LABEL AFTER GEOMETRY SECTION")
    feeds = list(input_rows(report))
    labels = re.findall(r"DATA CARD NO\.\s+\d+\s+(\S+)", report)
    factors = re.findall(r"NORMALIZATION FACTOR=\s*(\S+)", report)
    if code:
        if (
            errors != 1
            or labels != [code]
            or feeds
            or factors
            or obs.TRAILER.search(report)
            or "ANTENNA INPUT PARAMETERS" in report
        ):
            raise ValueError("missing early stop on unknown label")
    else:
        if errors or labels != ["FR", "EX", "XQ", "EN"] or obs.shape(report, 1) != "7/0":
            raise ValueError("invalid reference control")
        if len(feeds) != 2 or any(row[:3] != (1, 4, 1) for row in feeds):
            raise ValueError("expected two center-fed dipole results")
        if factors != (["7.50000E+01"] if case == "ex75" else []):
            raise ValueError("unexpected normalization")
    return dict(
        outcome="unknown_label" if errors else "solved",
        feeds=len(feeds),
        factor=factors[0] if factors else "-",
        impedance=" ".join(str(row[4]) for row in feeds) or "-",
    )


def replay(printed, control, output):
    output.mkdir(parents=True)
    for exe in binaries(printed, control):
        for case in CASES:
            data = deck(case)
            work = output / exe.name / case
            work.mkdir(parents=True)
            (work / "case.nec").write_bytes(data)
            original = exe.name == "nec"
            driver.invoke(exe, data if original else driver.INPUT, work, timeout=5)
            if (work / f"{exe.name}.stderr").read_bytes():
                raise ValueError(f"unexpected stderr from {exe.name}")
            report = (work / ("nec.stdout" if original else "case.out")).read_text(encoding="ascii")
            yield dict(
                case=case,
                program=exe.name,
                status=int((work / f"{exe.name}.status").read_text()),
                **observe(report, case),
                input_sha256=sha(data),
                listing_sha256=listing_hash(report),
            )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("printed", "control", "output"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--sources", type=Path, help="optional local xnec2c 4.4 source archives")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    tables = {"results.tsv": list(replay(args.printed, args.control, args.output))}
    if args.sources:
        tables["sources.tsv"] = list(audit(args.sources))
    for name, rows in tables.items():
        write_tsv(args.output / name, rows)
        if args.check and digest(args.output / name) != digest(HERE / name):
            raise ValueError(f"reference-impedance evidence differs in {name}")
        print(name, len(rows), "observations")


if __name__ == "__main__":
    main()
