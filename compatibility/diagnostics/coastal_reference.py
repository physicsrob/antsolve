"""Development study of one rejected SOMNEC pair. Never score or modify the archive."""

import argparse
from dataclasses import asdict
import hashlib
import json
from pathlib import Path
import re

from ..acceptance import capture, compare, reserve

MODEL = "fresh-9d773292e6918f6e"
RUN_SHA256 = "f4bc08bb0ca91df6973e96232823784d485a3adff43804fad8791dd93ed81f48"
NOTICE = (
    b"Note: The following floating-point exceptions are signalling: "
    b"IEEE_UNDERFLOW_FLAG IEEE_DENORMAL\n"
)
# SHA-256 of the reviewed input, original candidate listing and original native grid.
PINS = {
    "fixed": (
        "3361ea6a2a7694231159c9accf3a69152f34edb2c9a34c807d7eb572905d0642",
        "e27a73951c9350ef23d27fa73565fd0dde0f7356ae5aaf20e533ae375f25d504",
        "1fbdbf5045c91bfbac6acbfff839697135a5273df3fbc8ee3d2a9afe2d8976c9",
    ),
    "free": (
        "fad8b0050c28f05fdb941fa44bf364499ca7916428de318eb9102433d4f641e2",
        "eb6ca3fa4822518e12b092a36f0aae60fb5fe38a161948bfa79442158769af39",
        "5bd50bbfca45f8dce78a839e6d2f3d0229745cb09970c4ac65cad760d2e3e621",
    ),
}


def _review(archive, profile):
    raw = archive / "raw" / MODEL / profile
    pair = archive / "captures" / MODEL / profile
    candidate, table = pair / "candidate", raw / "table"
    grid = table / ("fort.21" if profile == "fixed" else "SOM2D.NEC")
    deck = (candidate / "input.nec").read_bytes()
    listing = (candidate / "listing.out").read_bytes()
    data = grid.read_bytes()
    if tuple(hashlib.sha256(b).hexdigest() for b in (deck, listing, data)) != PINS[profile]:
        raise ValueError(f"{profile} input, listing or grid differs from the reviewed bytes")
    log = (table / "stdout").read_bytes()
    if (
        (raw / "reference").exists()
        or (pair / "reference" / "capture-error").read_bytes() != b"SOMNEC generation failed"
        or (candidate / "status").read_bytes() != b"0\n"
        or (candidate / "stderr").read_bytes()
        or any((candidate / "effects").iterdir())
        or (table / "status").read_bytes() != b"0\n"
        or (table / "stderr").read_bytes() != NOTICE
        or b"NO CONVERGENCE" in log
        or b"STEP SIZE LIMITED" in log
    ):
        raise ValueError(f"{profile} capture differs from the reviewed failure")
    capture._check_table(data, dict(profile=profile, eps="81", sigma="5", mhz="1.83"))
    return deck, listing.decode("ascii"), grid


def _compare(folder, deck, listing):
    path = folder / "listing.out"
    text = path.read_text("ascii") if path.exists() else ""
    stderr = (folder / "stderr").read_text("ascii", errors="backslashreplace")
    status = (folder / "status").read_text("ascii").strip()
    nonfinite = [
        i
        for i, line in enumerate(text.splitlines(), 1)
        if re.search(r"\b(?:nan|inf(?:inity)?)\b", line, re.I)
    ]
    score = compare(
        text,
        listing,
        deck=deck,
        candidate_files={},
        reference_files={p.name: p.read_bytes() for p in (folder / "effects").iterdir()},
    )
    return dict(
        status=status,
        stderr=stderr,
        nonfinite_lines=nonfinite,
        comparison=asdict(score),
        clean_match=bool(status == "0" and not stderr and not nonfinite and score.passed),
    )


def run(archive, build, output):
    """Use two new native working directories, with no candidate or generator execution."""
    archive, build, output = archive.resolve(), build.resolve(), output.resolve()
    if output.is_relative_to(archive) or ".build" not in output.parent.parts:
        raise ValueError("use a fresh directory below .build outside the qualification archive")
    run_info = archive / "run.json"
    settings = capture._settings()
    if (
        capture._digest(run_info) != RUN_SHA256
        or (archive / "settings.json").read_bytes() != settings
    ):
        raise ValueError("unexpected original run or runtime settings")
    builds = json.loads(run_info.read_bytes())["builds"]
    if reserve.build_hashes(build) != {p: builds[p] for p in PINS}:
        raise ValueError("reference builds differ from the original registration")
    # Verify both sides before starting either native executable.
    cases = {p: _review(archive, p) for p in PINS}
    output.mkdir(mode=0o700)
    (output / "settings.json").write_bytes(settings)
    for profile, (deck, _, grid) in cases.items():
        work = output / profile
        capture._side(work, work / "raw", "reference", deck, profile, build, None, grid)
    results = {
        p: _compare(output / p / "reference", deck, listing)
        for p, (deck, listing, _) in cases.items()
    }
    summary = dict(
        study="development only",
        model=MODEL,
        original_run_sha256=RUN_SHA256,
        builds=builds,
        generator_stderr=NOTICE.decode("ascii"),
        results=results,
    )
    (output / "study.json").write_bytes(reserve.encode(summary))
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--build-root", type=Path, default=Path(".build"))
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    results = run(args.archive, args.build_root, args.output)
    print(reserve.encode(results).decode("ascii"), end="")
    return int(not all(result["clean_match"] for result in results.values()))


if __name__ == "__main__":
    raise SystemExit(main())
