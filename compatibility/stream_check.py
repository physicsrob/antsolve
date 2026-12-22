"""Measure memory for the file adapter and the in-memory API on the same sweep.

Run on Linux with one numerical thread. The parent checks the files after
the two worker processes exit, so comparison does not affect peak RSS.
"""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
COUNTS = (4, 64)
_WORKER = """
from pathlib import Path
import resource
import sys
from antsolve import simulate
from antsolve.__main__ import main

mode, deck, destination = sys.argv[1:]
if mode == "collect":
    run = simulate(Path(deck).read_bytes())
    Path(destination).write_bytes(run.listing.encode("ascii"))
else:
    if main([deck, "-o", destination]):
        raise RuntimeError("file adapter failed")
print(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
"""


def untimed(path):
    digest = sha256()
    with path.open("rb") as source:
        for line in source:
            if not line.lstrip().startswith(
                (b"FILL=", b"RUN TIME =", b"CP TIME TAKEN FOR FACTORIZATION")
            ):
                digest.update(line)
    return digest.hexdigest()


def measure(count, folder):
    src = (ROOT / "benchmarks/models/half.nec").read_text("ascii")
    record = "FR 0 1 0 0 299.792458 0.0"
    if src.count(record) != 1 or "RP 0 61 60 0" not in src:
        raise ValueError("unexpected dipole control")
    deck = folder / "dipole.nec"
    deck.write_text(src.replace(record, f"FR 0 {count} 0 0 290.0 0.125"), "ascii")
    row = dict(
        frequencies=count,
        samples=count * 61 * 60,
        input_sha256=sha256(deck.read_bytes()).hexdigest(),
    )
    for mode in ("collect", "stream"):
        destination = folder / (mode + ".out")
        result = subprocess.check_output(
            [sys.executable, "-B", "-c", _WORKER, mode, deck, destination],
            cwd=ROOT,
            env=dict(
                os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"
            ),
            timeout=300,
        )
        row[mode + "_peak_kib"] = int(result)
        if mode == "collect":
            row["untimed_sha256"] = untimed(destination)
            row["listing_bytes"] = destination.stat().st_size
        elif row["untimed_sha256"] != untimed(destination):
            raise ValueError("different output from the streaming and in-memory paths")
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.parse_args()
    if sys.platform != "linux":
        parser.error("Linux peak resident set measurements required")
    records = []
    for n in COUNTS:
        with TemporaryDirectory() as folder:
            records.append(measure(n, Path(folder)))
    print(json.dumps(records, indent=2))


if __name__ == "__main__":
    main()
