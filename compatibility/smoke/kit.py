"""Reproduce the NEC2DX smoke kit offline or from a fresh Fortran replay."""

import argparse
import csv
import io
import json
from pathlib import Path
from tempfile import TemporaryDirectory
from zipfile import ZipFile, ZipInfo

from ..fortran import pilot
from ..fortran.build import digest, sha
from ..fortran.driver import DX, execute
from . import check

HERE = Path(__file__).resolve().parent
ARCHIVE = "nec2dx-smoke.zip"
MODELS = (
    "half",
    "loaded",
    "folded",
    "phased",
    "monopole",
    "inverted_v",
    "horizontal_g1",
    "horizontal_g0",
    "horizontal_g2",
)
SWEEPS = ("FR_RP", "FR_XQ_RP", "FR_XQ_FR_RP")


def cases():
    """Pair only generic decks with the matching historical run and exact input bytes."""
    with (pilot.HERE / "results.tsv").open(encoding="ascii") as stream:
        records = {
            (r["group"], r["case"]): r
            for r in csv.DictReader(stream, delimiter="\t")
            if r["profile"] == DX.solver
        }
    models = pilot.BENCH / "models"
    for name in (*MODELS, *SWEEPS):
        if name in SWEEPS:
            data = pilot.sweep((models / "half.nec").read_bytes(), name.replace("_", " "), DX)
            row = records["order", name]
        else:
            data = (models / f"{name}.nec").read_bytes()
            row = records["core", name]
        if row["status"] != "completed" or sha(data) != row["input_sha256"]:
            raise ValueError(f"unexpected reference or deck for {name}")
        yield name.lower(), data, row


def provenance():
    manifest = pilot.HERE / "build.json"
    build = json.loads(manifest.read_bytes())
    archive = "nec2dx_src.zip"
    info = {
        "archive": build["archive_base"] + archive,
        "archive_sha256": build["archives"][archive],
        "build_manifest_sha256": digest(manifest),
        "results_tsv_sha256": digest(pilot.HERE / "results.tsv"),
        "compiler": build["compiler"],
        "target": build["target"],
        "executables": {k: build["executables"][k] for k in (DX.solver, DX.generator)},
        "sources": {k: v for k, v in build["sources"].items() if v["archive"] == archive},
        "runs": {
            name: {
                "pilot_case": row["case"],
                "untimed_listing_sha256": row["listing_sha256"],
                "grid_sha256": None if row["grid_sha256"] == "-" else row["grid_sha256"],
            }
            for name, _, row in cases()
        },
    }
    return (json.dumps(info, indent=2, sort_keys=True) + "\n").encode("ascii")


def capture(build, work):
    if digest(build / "build.json") != digest(pilot.HERE / "build.json"):
        raise ValueError("this replay needs the archived Fortran build profile")
    data = io.StringIO()
    writer = csv.writer(data, lineterminator="\n")
    writer.writerow(check.COLUMNS)
    for name, deck, row in cases():
        folder = work / name
        text = execute(build, folder, DX, deck)
        if pilot.listing_hash(text) != row["listing_sha256"]:
            raise ValueError(f"untimed listing differs for {name}")
        if row["grid_sha256"] != "-" and digest(folder / DX.table) != row["grid_sha256"]:
            raise ValueError(f"ground grid differs for {name}")
        for event in check.events(text):
            writer.writerow((name, *event))
    return data.getvalue().encode("ascii")


def package(csv_data):
    files = {
        "README.md": (HERE / "README.md").read_bytes(),
        "check.py": (HERE / "check.py").read_bytes(),
        "expected.csv": csv_data,
        "reference.json": provenance(),
    }
    files.update({f"decks/{name}.nec": data for name, data, _ in cases()})
    return bundle(files)


def bundle(files):
    """Produce a reproducible ZIP from a mapping of relative paths to file bytes."""
    files = dict(files)
    files["SHA256SUMS"] = "".join(f"{sha(files[name])}  {name}\n" for name in sorted(files)).encode(
        "ascii"
    )
    # Fixed metadata and uncompressed members avoid host and zlib variation.
    output = io.BytesIO()
    with ZipFile(output, "w") as bundle:
        for name, payload in sorted(files.items()):
            info = ZipInfo(name, (1980, 1, 1, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            bundle.writestr(info, payload)
    return output.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--build", type=Path, help="also reproduce the CSV using this Fortran build"
    )
    parser.add_argument("--out", type=Path, help="write to a fresh directory instead of comparing")
    args = parser.parse_args()
    if args.build:
        with TemporaryDirectory() as run:
            csv_data = capture(args.build, Path(run))
    else:
        csv_data = (HERE / "expected.csv").read_bytes()
    files = {"expected.csv": csv_data, ARCHIVE: package(csv_data)}
    if args.out:
        args.out.mkdir(parents=True, exist_ok=False)
    for name, data in files.items():
        if args.out:
            (args.out / name).write_bytes(data)
        elif (HERE / name).read_bytes() != data:
            raise SystemExit(f"archived {name} differs")
        print(sha(data), name)


if __name__ == "__main__":
    main()
