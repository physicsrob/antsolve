"""Package or verify the 12 shared examples in their January 1981 fixed columns."""

import argparse
import csv
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from ..fortran import driver, pilot
from ..fortran.build import digest, sha
from ..printed import replay
from . import check, kit

HERE = kit.HERE
ARCHIVE = "nec1981-smoke.zip"
RESULTS = HERE.parent / "historical/results.csv"
BUILD = HERE.parent / "printed/build.json"
SOIL = b"      13.0     0.005      7.15    0\n"
GRID = "b073e5aade3e63ef6a47d4212bdeda6ef3851fcb44b813c507fc8c8593e29013"


def cases():
    with RESULTS.open(encoding="ascii", newline="") as stream:
        pins = {(r["group"], r["case"]): r for r in csv.DictReader(stream)}
    decks = {(g, n): d for g, n, d, _ in pilot.fixtures(driver.I3)}
    for name in (*kit.MODELS, *kit.SWEEPS):
        key = "core" if name in kit.MODELS else "order", name
        data, row = decks[key], pins[key]
        if sha(data) != row["input_sha256"] or row["path"] != "memory":
            raise ValueError(f"changed historical fixture {name}")
        prepared, soil = driver.prepare(data, driver.I3)
        if prepared != data or bool(soil) != (name == "horizontal_g2"):
            raise ValueError(f"unexpected preprocessing {name}")
        if soil and soil != driver.Ground(13.0, 0.005, 7.15):
            raise ValueError("soil no longer matches somnec.in")
        yield name.lower(), data, row


def capture(printed):
    """Generate the selected CSV independently of the port's reference numbers."""
    printed = printed.resolve()
    if (printed / "build.json").read_bytes() != BUILD.read_bytes():
        raise ValueError("expected the pinned reconstruction")
    replay.verify_build(printed)
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(check.COLUMNS)
    with TemporaryDirectory() as temp:
        for name, data, row in cases():
            work = Path(temp) / name
            work.mkdir()
            if name == "horizontal_g2":
                replay.execute(printed, work, "somnec", SOIL)
                if digest(work / "fort.21") != GRID:
                    raise ValueError("unexpected 1981 ground grid")
            report = replay.execute(printed, work, "nec", data)
            if pilot.listing_hash(report) != row["printed_sha256"]:
                raise ValueError(f"untimed historical report changed for {name}")
            for event in check.events(report):
                writer.writerow((name, *event))
    return out.getvalue().encode("ascii")


def package(expected):
    info = json.loads(BUILD.read_bytes())
    info["executables"] = {k: info["executables"][k] for k in ("nec", "somnec")}
    info.update(build_manifest_sha256=digest(BUILD), grid_file_sha256=GRID, runs={})
    files = {
        "README.md": (HERE / "fixed.md").read_bytes(),
        "check.py": (HERE / "check.py").read_bytes(),
        "expected.csv": expected,
        "somnec.in": SOIL,
    }
    for name, data, row in cases():
        files[f"decks/{name}.nec"] = data
        info["runs"][name] = {
            "input_sha256": row["input_sha256"],
            "untimed_listing_sha256": row["printed_sha256"],
        }
    files["reference.json"] = (json.dumps(info, indent=2, sort_keys=True) + "\n").encode("ascii")
    return kit.bundle(files)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--printed", type=Path, help="also run the reconstructed NEC and SOMNEC")
    parser.add_argument("--out", type=Path, help="write a copy into a new directory")
    args = parser.parse_args()
    expected = (HERE / "expected.csv").read_bytes()
    if args.printed and capture(args.printed) != expected:
        raise ValueError("selected 1981 and NEC2DX observations differ")
    payload = package(expected)
    if args.out:
        args.out.mkdir(parents=True)
        (args.out / ARCHIVE).write_bytes(payload)
    elif (HERE / ARCHIVE).read_bytes() != payload:
        raise ValueError(f"archive changed: {ARCHIVE}")
    print(ARCHIVE, sha(payload))


if __name__ == "__main__":
    main()
