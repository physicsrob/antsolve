"""Execute only the generated, bounded wire jobs in this comparison."""

import csv
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from compatibility.fortran import driver

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
PARAMETERS = "ANTENNA INPUT PARAMETERS"


def rows(path):
    with path.open() as src:
        return list(csv.DictReader(src))


def emit(records):
    writer = None
    for record in records:
        if writer is None:
            writer = csv.DictWriter(sys.stdout, list(record), lineterminator="\n")
            writer.writeheader()
        writer.writerow(record)
        sys.stdout.flush()


def run(build, decks):
    """Group short jobs with NX. Keep each soil and its SOMNEC file isolated."""
    if not 1 <= len(decks) <= 12 or any(not d.endswith("EN\n") for d in decks):
        raise ValueError("unexpected deck batch")
    text = "NX\n".join(d.removesuffix("EN\n") for d in decks) + "EN\n"
    with TemporaryDirectory() as temp:
        output = driver.execute(
            build, Path(temp) / "job", driver.DX, text.encode("ascii")
        )
    if output.count(PARAMETERS) != len(decks):
        raise ValueError("expected one excitation per case")
    return output


def verify(build):
    record = json.loads((ROOT / "compatibility/fortran/build.json").read_text())
    for name in ("nec2dx", "somnec2d"):
        if (
            sha256((build / name).read_bytes()).hexdigest()
            != record["executables"][name]["sha256"]
        ):
            raise ValueError(f"expected the recorded native build of {name}")


def wire(tag, count, a, b, radius):
    return f"GW {tag} {count} " + " ".join(f"{v:.10g}" for v in (*a, *b, radius))
