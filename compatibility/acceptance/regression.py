"""Reuse a completed historical archive for development after a blind run.

The index pins the full native extract for every required profile, including
incomplete reports and external effects. Replay runs only the new wheel.
Keep the original selection, attempts and first decision intact.
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import os
from pathlib import Path
import shutil
import sys

from . import capture, qualify, reserve


def _fingerprint(base):
    """Hash relative names, file contents and empty directories in an extract."""
    if base.is_symlink() or not base.is_dir():
        raise ValueError("missing or linked reference extract")
    entries = {}
    for path in base.rglob("*"):
        name = path.relative_to(base).as_posix()
        if path.is_symlink() or not (path.is_file() or path.is_dir()):
            raise ValueError(f"unexpected reference member {name}")
        entries[name] = None if path.is_dir() else capture._digest(path)
    return qualify._digest(reserve.encode(entries))


def _references(root, plan, digest):
    references = {}
    for model, profile in plan.decks:
        base = root / model / profile / "reference"
        if any(p.is_symlink() for p in (root, base.parent.parent, base.parent)):
            raise ValueError("linked reference directory")
        references[f"{model}/{profile}"] = _fingerprint(base)
    return reserve.encode(dict(selection_sha256=digest, references=references))


def index(stage, digest, archive):
    doc, plan = capture._stage(stage, digest)
    run = json.loads((archive / "run.json").read_bytes(), object_pairs_hook=qualify._unique)
    if run["selection_sha256"] != digest or run["builds"] != doc["builds"]:
        raise ValueError("wrong reference run")
    return _references(archive / "captures", plan, digest)


def replay(stage, digest, archive, references, wheel, output, jobs=1):
    """Derive a new candidate-only run and retain the original scoring format."""
    doc, plan = capture._stage(stage, digest)
    if not 1 <= jobs <= 8 or not shutil.which("prlimit", path=os.defpath):
        raise ValueError("replay needs prlimit and 1 to 8 workers")
    if ".build" not in output.resolve().parent.parts:
        raise ValueError("keep replay material under .build")
    if index(stage, digest, archive) != references:
        raise ValueError("historical archive differs from the reference index")

    output.mkdir(mode=0o700, parents=True)
    root = output / "captures"
    for model, profile in plan.decks:
        relative = Path(model, profile, "reference")
        shutil.copytree(archive / "captures" / relative, root / relative, symlinks=True)
    if _references(root, plan, digest) != references:
        raise ValueError("copied reference extracts changed")
    candidate = capture._digest(wheel)
    installed = (output / wheel.name).resolve()
    shutil.copyfile(wheel, installed)
    if capture._digest(installed) != candidate:
        raise ValueError("wheel changed during preparation")

    # Only the candidate hash changes. Retain a full derived manifest so the
    # original checkout can also score the new captures without this module.
    doc["builds"]["candidate"] = candidate
    selection = reserve.encode(doc)
    derived = qualify._digest(selection)
    run = dict(id="regression-" + candidate[:12], selection_sha256=derived, builds=doc["builds"])
    provenance = dict(
        kind="development regression",
        original_selection_sha256=digest,
        references_sha256=qualify._digest(references),
        jobs=jobs,
    )
    (output / "selection.json").write_bytes(selection)
    (output / "run.json").write_bytes(reserve.encode(run))
    (output / "regression.json").write_bytes(reserve.encode(provenance))
    (output / "settings.json").write_bytes(capture._settings())

    def attempt(key):
        model, profile = key
        pair = root / model / profile
        raw = output / "raw" / model / profile
        return capture._attempt(
            model, profile, "candidate", pair, raw, plan.decks[key], None, installed
        )

    with (
        ThreadPoolExecutor(max_workers=jobs) as pool,
        (output / "runtime.jsonl").open("x", encoding="ascii") as log,
    ):
        tasks = [pool.submit(attempt, key) for key in plan.decks]
        for n, future in enumerate(as_completed(tasks), 1):
            result = future.result()
            print(json.dumps(result), file=log, flush=True)
            print(f"Completed {n}/{len(tasks)} regression pairs", file=sys.stderr, flush=True)

    if _references(root, plan, digest) != references or capture._digest(installed) != candidate:
        raise ValueError("replay files changed during execution")
    result = qualify.score(selection, derived, output)
    (output / "decision.json").write_bytes(reserve.encode(result))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--digest", required=True)
    parser.add_argument("--archive", type=Path, required=True)
    commands = parser.add_subparsers(dest="action", required=True)
    commands.add_parser("index", help="write historical reference hashes to stdout")
    check = commands.add_parser("replay", help="run another wheel on the same inputs")
    check.add_argument("--references", type=Path, required=True)
    check.add_argument("--wheel", type=Path, required=True)
    check.add_argument("--output", type=Path, required=True)
    check.add_argument("--jobs", type=int, default=1)
    args = parser.parse_args()
    base = (args.stage, args.digest, args.archive)
    if args.action == "index":
        sys.stdout.buffer.write(index(*base))
    else:
        decision = replay(*base, args.references.read_bytes(), args.wheel, args.output, args.jobs)
        print(json.dumps(decision["summary"], sort_keys=True))
        if not decision["summary"]["meets_99_percent"]:
            raise SystemExit(1)


if __name__ == "__main__":
    main()
