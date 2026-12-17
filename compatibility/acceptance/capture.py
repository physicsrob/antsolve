"""Capture one registered comparison with pinned software and exact input bytes.

Run only the source-reviewed, bounded public selections in this repository.
The Fortran executables are legacy programs. This is not an input sandbox.
The offline scorer is a separate command and never runs the candidate.
"""

import argparse
import hashlib
from decimal import Decimal
import json
import math
import os
from pathlib import Path
import platform
import shutil
import struct
import subprocess
import sys
from time import monotonic
from importlib.metadata import version

from ..fortran import driver
from . import catalog, fresh, qualify, reserve
from .reserve_cards import _spell

# Candidate subprocess imports from the wheel archive in an otherwise empty cwd.
# -I ignores the checkout and PYTHONPATH. -B keeps the working directory clean.
_RUN = """
from pathlib import Path
import sys
wheel = Path(sys.argv.pop(1)).resolve()
sys.path.insert(0, str(wheel))
import necneo
if not Path(necneo.__file__).is_relative_to(wheel):
    raise ImportError(necneo.__file__)
from necneo.__main__ import main
raise SystemExit(main())
"""
_LIMITS = {"as": 16 << 30, "fsize": 512 << 20, "core": 0, "cpu": 3600}
_WALL = 4500
_ENV = {
    "LC_ALL": "C",
    "LANG": "C",
    "PATH": os.defpath,
    "OPENBLAS_NUM_THREADS": "1",
    "OMP_NUM_THREADS": "1",
    "MKL_NUM_THREADS": "1",
}
_SCRATCH = {f"fort.{unit}" for unit in range(11, 20)}


def _digest(path):
    sha = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            sha.update(block)
    return sha.hexdigest()


def _stage(folder, digest):
    """Verify all staged bytes and the independent source lock before any process starts."""
    data = (folder / "selection.json").read_bytes()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError("selection differs from its registration")
    doc = qualify.register(data)
    decks = {}
    for model in doc["models"]:
        for profile in qualify.PROFILES:
            if "excluded" in model[profile]:
                continue
            path = folder / "inputs" / model["id"] / profile / "input.nec"
            decks[model["id"], profile] = path.read_bytes()
    audit = json.loads((folder / "audit.json").read_bytes(), object_pairs_hook=qualify._unique)
    ground = json.loads((folder / "ground.json").read_bytes(), object_pairs_hook=qualify._unique)
    plan = reserve.Plan(doc["models"], audit, ground, decks)
    supported = {
        reserve.PLAN_SHA256,
        catalog.PLAN_SHA256,
        catalog.COMBINED_SHA256,
        fresh.PLAN_SHA256,
        # Five bounded wire programs, registered in evidence/phase3/dev6/spot.
        "948811eb3da2578bce7b421ebe881515f42855d6eff93cba11bcd13610f925a2",
    }
    if plan.digest() not in supported:
        raise ValueError("inputs do not belong to a reviewed selection")
    return doc, plan


def _invoke(work, args, stdin):
    """Keep original input, streams and status, including alarms and nonzero exits."""
    limits = ["prlimit", *(f"--{k}={v}" for k, v in _LIMITS.items()), "--"]
    (work / "stdin").write_bytes(stdin)
    with (work / "stdout").open("xb") as out, (work / "stderr").open("xb") as err:
        try:
            result = subprocess.run(
                [*limits, *args],
                cwd=work,
                env=_ENV,
                input=stdin,
                stdout=out,
                stderr=err,
                check=False,
                timeout=_WALL,
            )
            status = str(result.returncode)
        except subprocess.TimeoutExpired:
            status = "timeout"
        except OSError as exc:
            err.write(str(exc).encode())
            status = "launch-error"
    (work / "status").write_text(status + "\n", encoding="ascii")
    return status


def _ground(work, entry, build):
    """Prepare the historical input only. The candidate generates its own table."""
    fixed = entry["profile"] == "fixed"
    program = "somnec" if fixed else "somnec2d"
    path = build / ("printed" if fixed else "reference") / program
    manifest = reserve.HERE.parent / ("printed" if fixed else "fortran") / "build.json"
    if _digest(path) != json.loads(manifest.read_bytes())["executables"][program]["sha256"]:
        raise ValueError("unverified SOMNEC executable")
    # The 1981 generator uses 3E10.3. Without a decimal point even an
    # integer mantissa such as 13 would be read as 0.013.
    fields = [
        _spell(Decimal(entry[k]), 10 if fixed else 24, fixed=fixed) for k in ("eps", "sigma", "mhz")
    ]
    payload = (
        ("".join(f"{x:>10}" for x in fields) + "    0\n").encode("ascii")
        if fixed
        else driver.Ground(*fields).stdin(driver.DX)
    )
    work.mkdir(parents=True)
    status = _invoke(work, [path], payload)
    log = (work / "stdout").read_bytes()
    if (
        status != "0"
        or (work / "stderr").read_bytes()
        or b"NO CONVERGENCE" in log
        or b"STEP SIZE LIMITED" in log
    ):
        raise ValueError("SOMNEC generation failed")
    table = work / ("fort.21" if fixed else "SOM2D.NEC")
    if not table.is_file() or not table.stat().st_size:
        raise ValueError("missing SOMNEC table")
    _check_table(table.read_bytes(), entry)
    return table


def _check_table(raw, entry):
    """Verify the generator's GNU record independently of the candidate."""
    table = struct.Struct("<2150d6" + ("q" if entry["profile"] == "fixed" else "i"))
    marker = struct.pack("<i", table.size)
    if len(raw) != table.size + 8 or raw[:4] != marker or raw[-4:] != marker:
        raise ValueError("unexpected grid framing")
    samples = table.unpack_from(raw, 4)
    if not all(map(math.isfinite, samples)) or samples[-6:] != (11, 17, 9, 10, 5, 8):
        raise ValueError("invalid grid samples or dimensions")
    eps, sigma, mhz = (float(entry[k]) for k in ("eps", "sigma", "mhz"))
    expected = complex(eps, -sigma * 299.8 / mhz * 59.96)
    if abs(complex(*samples[-20:-18]) / expected - 1) > 1e-10:
        raise ValueError("generator soil differs from registered request")


def _copy(source, target):
    """Share storage with the retained raw run on the same volume."""
    if source.is_symlink() or not source.is_file():
        raise ValueError(f"unexpected output type at {source}")
    os.link(source, target)


def _side(pair, raw, side, deck, profile, build, wheel, table):
    """Retain a normalized extract alongside every original file."""
    work = raw / side
    target = pair / side
    work.mkdir(parents=True)
    (target / "effects").mkdir(parents=True)
    fixed = profile == "fixed"
    native = side == "reference"
    (work / "case.nec").write_bytes(deck)
    if not native:
        table = None
    if table:
        shutil.copyfile(table, work / table.name)
    if native:
        path = build / ("printed/nec" if fixed else "reference/nec2dx")
        args = [path]
        stdin = deck if fixed else driver.INPUT
    else:
        args = [
            sys.executable,
            "-I",
            "-B",
            "-c",
            _RUN,
            wheel,
            "case.nec",
            "-o",
            "case.out",
            "--dialect",
            "fixed-bz" if fixed else "free",
        ]
        stdin = b""
    status = _invoke(work, args, stdin)
    if (work / "case.nec").read_bytes() != deck or (
        table and _digest(work / table.name) != _digest(table)
    ):
        raise ValueError("program modified an input file")
    _copy(work / "case.nec", target / "input.nec")
    for name in ("stderr", "status"):
        _copy(work / name, target / name)
    listing = "stdout" if native and fixed else "case.out"
    if (work / listing).exists():
        _copy(work / listing, target / "listing.out")
    ignore = {"status", "stdin", "stdout", "stderr", "case.nec", listing}
    if table:
        ignore.add(table.name)
    if native:
        ignore.update(_SCRATCH)
    elif (work / "stdout").stat().st_size:
        raise ValueError("candidate wrote unsolicited stdout")
    for path in work.iterdir():
        if path.name not in ignore:
            _copy(path, target / "effects" / path.name)
    return status


def _attempt(model, profile, side, pair, raw, deck, build, wheel, medium=None):
    """Keep a failed launch visible even when the expected files are incomplete."""
    started = monotonic()
    try:
        # The native table is a prerequisite only for the reference.
        # Even if it fails, retain an independent candidate attempt.
        table = _ground(raw / "table", medium, build) if medium and side == "reference" else None
        code = _side(pair, raw, side, deck, profile, build, wheel, table)
    except (OSError, ValueError) as exc:
        code = f"capture error: {exc}"
        # An extra member invalidates even an apparently complete capture.
        (pair / side).mkdir(parents=True, exist_ok=True)
        (pair / side / "capture-error").write_text(str(exc))
    return dict(
        id=model, profile=profile, side=side, status=code, seconds=round(monotonic() - started, 4)
    )


def capture(plan, archive, build, wheel, *, resume=False):
    """Claim a pair before launch. An interruption keeps both sides spent."""
    ground = {(r["id"], r["profile"]): r for r in plan.ground}
    for n, ((model, profile), deck) in enumerate(plan.decks.items(), 1):
        raw = archive / "raw" / model / profile
        pair = archive / "captures" / model / profile
        if resume and raw.is_dir():
            print(f"Already attempted {n}/{len(plan.decks)}", flush=True)
            continue
        if pair.exists():
            raise ValueError("capture already exists without a recorded attempt")
        raw.mkdir(parents=True)
        t0 = monotonic()
        medium = ground.get((model, profile))
        for side in ("reference", "candidate"):
            row = _attempt(model, profile, side, pair, raw, deck, build, wheel, medium)
            with (archive / "runtime.jsonl").open("a", encoding="ascii") as stream:
                print(json.dumps(row), file=stream)
        print(
            f"Completed {n}/{len(plan.decks)} pairs in {monotonic()-t0:.2f} s for this pair",
            flush=True,
        )


def _settings():
    return reserve.encode(
        dict(
            wall_seconds=_WALL,
            limits=_LIMITS,
            environment=_ENV,
            python=platform.python_version(),
            numpy=version("numpy"),
            torch=version("torch"),
            platform=platform.platform(),
        )
    )


def run(stage, digest, build, wheel, output, name, *, resume=False):
    """Require a fresh destination or continue only unattempted pairs."""
    doc, plan = _stage(stage, digest)
    qualify._name(name)
    builds = dict(**reserve.build_hashes(build), candidate=_digest(wheel))
    if builds != doc["builds"]:
        raise ValueError("execution artifacts differ from the registered builds")
    if not shutil.which("prlimit", path=os.defpath):
        raise OSError("prlimit is required for resource bounds")
    if ".build" not in output.resolve().parent.parts:
        raise ValueError("keep raw deck material under .build")
    run_metadata = reserve.encode(dict(id=name, selection_sha256=digest, builds=builds))
    settings = _settings()
    installed = output / wheel.name
    if resume:
        if (output / "run.json").read_bytes() != run_metadata or (
            output / "settings.json"
        ).read_bytes() != settings:
            raise ValueError("cannot resume with different registration, builds or runtime")
    else:
        output.mkdir(mode=0o700, parents=True)
        (output / "run.json").write_bytes(run_metadata)
        (output / "settings.json").write_bytes(settings)
        shutil.copyfile(wheel, installed)
    if _digest(installed) != builds["candidate"]:
        raise ValueError("wheel changed during capture preparation")
    capture(plan, output, build.resolve(), installed.resolve(), resume=resume)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", type=Path, required=True)
    parser.add_argument("--digest", required=True)
    parser.add_argument("--wheel", type=Path, required=True)
    parser.add_argument("--build-root", type=Path, default=Path(".build"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--name", required=True)
    parser.add_argument(
        "--resume", action="store_true", help="skip every started pair, even if incomplete"
    )
    args = parser.parse_args()
    run(
        args.stage,
        args.digest,
        args.build_root,
        args.wheel,
        args.output,
        args.name,
        resume=args.resume,
    )


if __name__ == "__main__":
    main()
