"""Capture NEC2DX traces for the closed set of generated order probes."""

import argparse
import json
from pathlib import Path

from ..fortran.build import sha
from ..fortran.driver import DX, execute
from ..fortran.pilot import listing_hash
from . import probes
from .trace import trace

EVIDENCE = Path(__file__).with_name("reference.jsonl")


def capture(build, output):
    manifest = (build / "build.json").read_bytes()
    solver = json.loads(manifest)["executables"][DX.solver]
    output.mkdir(parents=True, exist_ok=False)
    (output / "build.json").write_bytes(manifest)
    path = output / EVIDENCE.name
    with path.open("x", encoding="ascii", newline="\n") as f:
        header = {
            "solver": DX.solver,
            "binary_sha256": solver["sha256"],
            "build_sha256": sha(manifest),
        }
        print(json.dumps(header), file=f)
        for p in probes():
            directory = output / p.name
            text = execute(build, directory, DX, p.deck)
            if (directory / "case.nec").read_bytes() != p.deck:
                raise ValueError(f"unexpected adaptation of {p.name}")
            row = dict(
                name=p.name,
                sequence=p.sequence,
                input_sha256=sha(p.deck),
                listing_sha256=listing_hash(text),
                **trace(p, text),
            )
            print(json.dumps(row, separators=(",", ":")), file=f)
    return path


def evidence():
    """Pair current inputs with pinned rows. Fail on omission, reordering or drift."""
    header, *rows = map(json.loads, EVIDENCE.read_text("ascii").splitlines())
    if header["solver"] != DX.solver:
        raise ValueError("wrong solver profile")
    for p, row in zip(probes(), rows, strict=True):
        if (p.name, p.sequence, sha(p.deck)) != (row["name"], row["sequence"], row["input_sha256"]):
            raise ValueError(f"input does not match reference for {p.name}")
        yield p, row


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument(
        "--output", type=Path, required=True, help="new directory for raw jobs and summary"
    )
    parser.add_argument(
        "--check", action="store_true", help="require exact replay of the pinned build and results"
    )
    args = parser.parse_args()
    path = capture(args.build, args.output)
    if args.check and path.read_bytes() != EVIDENCE.read_bytes():
        raise SystemExit(f"Reference replay differs. Inspect {path}")
    print(f"Wrote {sum(1 for _ in probes())} NEC2DX cases to {path}")


if __name__ == "__main__":
    main()
