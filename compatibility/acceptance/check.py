"""Offline compatibility check of a fresh wheel against the dev6 decisions.

Use the historical references already captured for each deck. The new wheel
may differ from dev6. The workload, readers, limits and past decisions may not.
"""

import argparse
from contextlib import redirect_stderr
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory, mkdtemp
import unittest

from . import capture, inventory, regression, reserve, scorecard
from .outcomes import COASTAL, DEV6, changes, coastal_reference, read

ROOT = Path(__file__).resolve().parents[2]
LOCK = "8ecd559bec2d5df9ac386a63baa246eba20cc45ef5cceb4f896f446fb1718c3d"
# Directory names in the local cache and in the original registration.
PUBLIC = {
    "first": ("phase3-qualification", DEV6.parent / "qualification"),
    "second": ("phase3-fresh-qualification", DEV6.parent / "fresh"),
    "spot": ("dev6-freeze", DEV6 / "spot"),
}


def verify_rules():
    """Later spot results and development scorecards supplement the pre-run lock."""
    extra = DEV6 / "check.sha256"
    if capture._digest(extra) != LOCK:
        raise ValueError("dev6 check manifest changed")
    for path in (extra, DEV6 / "baseline.sha256"):
        for row in path.read_text("ascii").splitlines():
            expected, name = row.split("  ", 1)
            # No native executable or prior wheel is run in a regression.
            if name.startswith(("dist/", ".build/")):
                continue
            if capture._digest(ROOT / name) != expected:
                raise ValueError(f"frozen dev6 file changed: {name}")


def inputs(cache, label):
    folder, registration = PUBLIC[label]
    stage = cache / folder / "stage"
    archive = cache / folder / "run"
    digest = capture._digest(registration / "selection.json")
    references = (registration / "references.json").read_bytes()
    return stage, digest, archive, references


def preflight(cache):
    """Catch missing or stale inputs before spending time on the new build."""
    verify_rules()
    for name in (
        "recovered-run",
        "variants",
        "phase3-coastal-study",
        *(s[0] for s in PUBLIC.values()),
    ):
        if not (cache / name).is_dir():
            raise ValueError(f"missing {cache / name}. Set COMPAT_CACHE to the archive root")
    (coast,) = (m for m in read(DEV6 / "second/selection.json")["models"] if m["id"] == COASTAL)
    for profile in inventory.PROFILES:
        coastal_reference(coast[profile], profile, cache)
    for label in PUBLIC:
        stage, digest, archive, references = inputs(cache, label)
        if regression.index(stage, digest, archive) != references:
            raise ValueError(f"{label} historical reference index changed")


def build_wheel(output):
    """Build from the working files, ignoring stale build/lib, dist and egg-info."""
    from tests.check_wheel import check

    with TemporaryDirectory(dir=output) as work:
        for name in ("pyproject.toml", "MANIFEST.in", "README.md", "docs/package.md"):
            dest = Path(work) / name
            dest.parent.mkdir(exist_ok=True)
            shutil.copyfile(ROOT / name, dest)
        shutil.copytree(
            ROOT / "necneo", Path(work) / "necneo", ignore=shutil.ignore_patterns("__pycache__")
        )
        with (output / "build.log").open("wb") as log:
            subprocess.run(
                [
                    sys.executable,
                    "-I",
                    "-c",
                    "from setuptools.build_meta import build_wheel; import sys; build_wheel(sys.argv[1])",
                    str(output),
                ],
                cwd=work,
                env={**os.environ, "SOURCE_DATE_EPOCH": "1797500769"},
                stdout=log,
                stderr=subprocess.STDOUT,
                check=True,
            )
    (wheel,) = output.glob("*.whl")
    check(wheel)
    return wheel


def development(cache, output, wheel):
    """Check the same wheel through the in-memory API and historical controls."""
    sys.path.insert(0, str(wheel))
    import necneo

    if not Path(necneo.__file__).is_relative_to(wheel):
        raise ImportError(f"wrong candidate imported: {necneo.__file__}")
    study = cache / "recovered-run"
    status = {}
    for suite in ("smoke", "inventory", "variants"):
        source = cache / "variants" if suite == "variants" else study
        results = [
            scorecard.evaluate(f, source, necneo.simulate, unsupported=necneo.Unsupported)
            for f in inventory.fixtures(suite)
        ]
        counts = scorecard.write(output / suite, results)
        (joint,) = (r for r in counts if r["profile"] == "joint" and r["cohort"] == "all")
        problems = scorecard.regressions(DEV6.parent / suite / "scorecard.tsv", results)
        status[suite] = dict(
            passed=joint["passed"],
            models=joint["models"],
            guarded=joint["guarded"],
            regressions=problems,
        )
        show(suite, status[suite])

    # Keep the 12 guarded cases outside the historical pass count, while still
    # testing their candidate-only behavior alongside the 81 order probes.
    os.environ["NECNEO_STUDY"] = str(study)
    tests = unittest.defaultTestLoader.loadTestsFromName("tests.test_backend_replay")
    controls = unittest.TextTestRunner().run(tests)
    if not controls.wasSuccessful() or controls.skipped or controls.testsRun != 2:
        raise ValueError("sequence or guarded-input control failed or was skipped")
    return status


def public(label, cache, output, wheel, jobs, wheel_sha256):
    folder = output / label
    folder.mkdir()
    baseline = read(DEV6 / label / "decision.json")
    print(f"{label}: replaying {baseline['summary']['models']} public programs", flush=True)
    with TemporaryDirectory(dir=folder) as temp:
        replay = Path(temp) / "replay"
        with (folder / "progress.log").open("w") as stream, redirect_stderr(stream):
            decision = regression.replay(*inputs(cache, label), wheel, replay, jobs)
        if decision["run"]["builds"]["candidate"] != wheel_sha256:
            raise ValueError(f"candidate changed before the {label} replay")
        for name in ("selection", "decision", "run", "settings", "regression"):
            shutil.copyfile(replay / f"{name}.json", folder / f"{name}.json")
        diff = changes(baseline, decision, replay, cache)
        if diff["regressions"]:
            shutil.move(replay, folder / "failed-replay")
    summary = decision["summary"]
    return dict(passed=summary["passed"], models=summary["models"], **diff)


def show(label, row):
    guards = f" ({row['guarded']} guarded)" if row.get("guarded") else ""
    print(f"{label}: {row['passed']}/{row['models']} models passed{guards}", flush=True)
    for kind in ("exceptions", "regressions", "improvements"):
        for message in row.get(kind, []):
            print(f"  {kind}: {message}", flush=True)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path(".build"))
    parser.add_argument("--jobs", type=int, choices=range(1, 9), default=4)
    args = parser.parse_args(argv)
    cache = args.cache.resolve()
    try:
        preflight(cache)
        reports = ROOT / ".build/check-compatibility"
        reports.mkdir(parents=True, exist_ok=True)
        output = Path(mkdtemp(prefix="run-", dir=reports))
        print(f"Reports: {output}", flush=True)
        wheel = build_wheel(output)
        wheel_sha256 = capture._digest(wheel)
        suites = development(cache, output, wheel)
        for label in PUBLIC:
            suites[label] = public(label, cache, output, wheel, args.jobs, wheel_sha256)
            show(label, suites[label])
        verify_rules()
        from tests.check_wheel import verify_contents

        verify_contents(wheel)
        if capture._digest(wheel) != wheel_sha256:
            raise ValueError("candidate changed during the check")
        count = sum(len(row["regressions"]) for row in suites.values())
        summary = dict(
            baseline="compatibility-dev6",
            wheel=wheel.name,
            wheel_sha256=wheel_sha256,
            suites=suites,
            regressions=count,
        )
        (output / "summary.json").write_bytes(reserve.encode(summary))
        print(f"{count} regressions against compatibility-dev6. See {output / 'summary.json'}")
        return int(bool(count))
    except (OSError, ValueError, ImportError, subprocess.CalledProcessError) as exc:
        print(f"Compatibility check incomplete: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    raise SystemExit(main())
