"""Run the ten 1981 examples and small field-reading controls from the reconstructed source."""

import argparse
import json
import math
from pathlib import Path
import re
import struct

from experiments.check_reports import input_rows
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from compatibility.lineage import cards, ground
from compatibility.lineage.replay import write_tsv
from compatibility.models import observations as obs
from . import HERE, LISTING, SOURCES
from .build import TARGETS

SOIL = b"        4.      .001       10.    1\n"
MATRIX = re.compile(
    r"MATRIX FILE STORAGE - +NO. BLOCKS= +(\d+) COLUMNS PER BLOCK= +(\d+) COLUMNS IN LAST BLOCK= +(\d+)"
)
# (number of blocks, columns in each full block, used in last block)
BLOCKS = {"guide05": (4, 25, 3), "guide06": (8, 16, 9), "trailing": (3, 28, 14)}
GRID_BYTES = 17248
NGF = (128, 1728, 1728, 1152, 1152, 576, 64, GRID_BYTES, 576, 1096, 13824)
CASES = ("guide01-04", "guide05", "guide06", "guide07-08", "guide09", "guide10")


def records(data):
    """Read positive, unsplit GNU sequential records with 4-byte length markers."""
    offset = 0
    while offset < len(data):
        n = int.from_bytes(data[offset : offset + 4], "little", signed=True)
        end = offset + 4 + n
        if n <= 0 or end + 4 > len(data) or data[offset : offset + 4] != data[end : end + 4]:
            raise ValueError(f"bad unformatted record at byte {offset}")
        yield data[offset + 4 : end]
        offset = end + 4


def verify_grid(payload):
    """Check the precise 3E10.3,I5 example and all published sample locations."""
    if len(payload) != GRID_BYTES:
        raise ValueError("unexpected ground table length")
    floats = struct.unpack("<2150d", payload[:-48])
    if not all(map(math.isfinite, floats)):
        raise ValueError("nonfinite ground sample")
    if struct.unpack("<6q", payload[-48:]) != (11, 17, 9, 10, 5, 8):
        raise ValueError("unrecognized 64-bit dimensions")
    expected = (
        4.0,
        -1.7976008,
        0.02,
        0.05,
        0.1,
        0.1745329252,
        0.0872664626,
        0.1745329252,
        0.0,
        0.2,
        0.2,
        0.0,
        0.0,
        0.3490658504,
    )
    if any(
        not math.isclose(a, b, rel_tol=1e-14) for a, b in zip(floats[-14:], expected, strict=True)
    ):
        raise ValueError("unexpected soil or interpolation grid")
    seen = set()
    for index, pair in ground.samples():
        values = floats[2 * index : 2 * index + 2]
        if tuple(f"{v:.5E}" for v in values) != pair:
            raise ValueError(f"ground checkpoint {index} changed")
        seen.add(index)
    if len(seen) != 60:
        raise ValueError("incomplete ground comparison")


def verify_files(name, directory, report):
    """A successful stop does not suffice. Check the storage path as well."""
    layout = BLOCKS.get(name)
    found = [tuple(map(int, x)) for x in MATRIX.findall(report)]
    if found != ([layout] if layout else []):
        raise ValueError(f"unexpected disk storage layout for {name}")
    units = sorted(directory.glob("fort.*"))
    numbers = [int(p.suffix[1:]) for p in units]
    required = [11, 12, 13, 14] if layout else [20, 21] if name == "guide10" else []
    if numbers != required:
        raise ValueError(f"unexpected file units {numbers}")
    contents = {
        unit: list(records(path.read_bytes())) for unit, path in zip(numbers, units, strict=True)
    }
    if layout:
        count, width, last = layout
        expected = 16 * width * ((count - 1) * width + last)
        if any(list(map(len, blocks)) != [expected] * count for blocks in contents.values()):
            raise ValueError("invalid on-disk matrix size")
    if name == "guide10":
        (table,) = contents[21]
        verify_grid(table)
        if tuple(map(len, contents[20])) != NGF or contents[20][7] != table:
            raise ValueError("invalid saved numerical Green's function")
        if report.count("SOMMERFELD SOLUTION") < 2 or "FUNCTION FILE ON TAPE 20" not in report:
            raise ValueError("missing ground solve or WG")
    return [
        dict(
            unit=k,
            records=len(rows),
            bytes=sum(len(row) + 8 for row in rows),
            sha256=digest(directory / f"fort.{k}"),
        )
        for k, rows in contents.items()
    ]


def execute(base, directory, program, deck):
    driver.invoke(base / program, deck, directory)
    if (directory / f"{program}.stderr").read_bytes():
        raise ValueError(f"unexpected stderr from {program}")
    return (directory / f"{program}.stdout").read_text(encoding="ascii")


def run(base, output, name, deck, jobs, program):
    directory = output / "runs" / program / name
    directory.mkdir(parents=True)
    if name == "guide10":
        generator = "somnec" if program == "nec" else "somnec-gnu"
        text = execute(base, directory, generator, SOIL)
        if "GROUND INTERPOLATION GRID" not in text:
            raise ValueError("missing requested printed grid")
        (payload,) = records((directory / "fort.21").read_bytes())
        verify_grid(payload)
    report = execute(base, directory, program, deck)
    shape = obs.shape(report, jobs)
    files = verify_files(name.removesuffix("-positive"), directory, report)
    index = {p.name: digest(p) for p in sorted(directory.iterdir()) if p.is_file()}
    (directory / "hashes.json").write_text(json.dumps(index, indent=2) + "\n")
    return (
        report,
        dict(
            program=program,
            name=name,
            segments_patches=shape,
            input_sha256=sha(deck),
            listing_sha256=listing_hash(report),
        ),
        files,
    )


def comparisons(report, name, program):
    jobs = obs.NX.split(report)
    for item in cards.checkpoints():
        if item["name"] != name.removesuffix("-positive"):
            continue
        value = obs.observed(jobs[int(item["job"]) - 1], item)
        imag = item["imag"]
        target = complex(float(item["value"]), float(imag) if imag != "-" else 0.0)
        yield dict(
            program=program,
            name=name,
            id=item["id"],
            page=item["page"],
            metric=item["metric"],
            expected=item["value"],
            expected_imag=imag,
            observed=value.real,
            observed_imag=value.imag if imag != "-" else "-",
            exact=int(value == target),
        )


def verify_build(base):
    manifest = json.loads((base / "build.json").read_text())
    if manifest["listing_sha256"] != LISTING or manifest["source_sha256"] != SOURCES:
        raise ValueError("unexpected transcription")
    for name in TARGETS:
        entry = manifest["executables"][name]
        if entry["sha256"] != digest(base / name) or entry["source_sha256"] != digest(
            base / (name + ".f")
        ):
            raise ValueError(f"unexpected executable or source for {name}")


def replay(base, output, check=False):
    base = base.resolve()
    verify_build(base)
    output.mkdir(parents=True)
    runs, results, files, probes = [], [], [], []
    for name, jobs, _, fixed, ink in cards.guides():
        variants = [(name, fixed, "nec"), (name, fixed, "nec-gnu")]
        if ink != fixed:
            variants.append((name + "-positive", ink, "nec"))
        for label, deck, program in variants:
            report, row, side = run(base, output, label, deck, jobs, program)
            runs.append(row)
            files.extend(dict(program=program, name=label, **f) for f in side)
            results.extend(comparisons(report, label, program))
    for name, deck in cards.probes().items():
        report, row, side = run(base, output, name, deck, 1, "nec")
        files.extend(dict(program="nec", name=name, **f) for f in side)
        feed = list(input_rows(report))
        if len(feed) != int(name != "sc"):
            raise ValueError(f"unexpected feed count for {name}")
        _, _, v, i, z, _ = feed[0] if feed else [None] * 6
        probes.append(
            dict(
                **row,
                volts=v.real if feed else "-",
                amps=i.real if feed else "-",
                amps_imag=i.imag if feed else "-",
                ohms=z.real if feed else "-",
                ohms_imag=z.imag if feed else "-",
            )
        )
    for table, rows in [
        ("runs", runs),
        ("comparisons", results),
        ("files", files),
        ("probes", probes),
    ]:
        path = output / (table + ".tsv")
        write_tsv(path, rows)
        if check and path.read_bytes() != (HERE / "evidence" / path.name).read_bytes():
            raise ValueError(f"{path.name} differs from the recorded run")
    for program in ("nec", "nec-gnu"):
        selected = [r for r in results if r["program"] == program and r["name"] in CASES]
        print(f"{program}   {sum(r['exact'] for r in selected)}/{len(selected)} exact checkpoints")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--printed", type=Path, default=Path(".build/printed"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    replay(args.printed, args.output, args.check)
