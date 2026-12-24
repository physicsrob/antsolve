"""Run the original NEC-2 release checks against a wheel built from this checkout."""

from pathlib import Path
import shutil
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
# The replay checks the original deck bytes, including comment cards. This
# revision predates the addition of attribution comments to distributed copies.
REFERENCE = "ea3f2d255940d2911d1f4192d42fde5f9d580106"


def prepare(folder):
    """Use the frozen readers and scorecards, and today's package and build checks."""
    archive = folder / "reference.tar"
    subprocess.run(
        [
            "git",
            "archive",
            "-o",
            str(archive),
            REFERENCE,
            "benchmarks",
            "compatibility",
            "experiments",
            "tests",
        ],
        cwd=ROOT,
        check=True,
    )
    with tarfile.open(archive) as data:
        data.extractall(folder, filter="data")
    for name in (
        "antsolve",
        "pyproject.toml",
        "MANIFEST.in",
        "README.md",
        "docs",
        "examples",
        "tests/fixtures",
        "LICENSE",
        "NOTICE",
        ".build",
    ):
        (folder / name).symlink_to(ROOT / name)
    for name in ("build_wheel.py", "check_wheel.py", "release_terms.py", "wheel_smoke.py"):
        shutil.copyfile(ROOT / "tests" / name, folder / "tests" / name)


if __name__ == "__main__":
    (ROOT / ".build").mkdir(exist_ok=True)
    with TemporaryDirectory() as directory:
        prepare(Path(directory))
        raise SystemExit(
            subprocess.call(
                [sys.executable, "-m", "compatibility.acceptance.check", *sys.argv[1:]],
                cwd=directory,
            )
        )
