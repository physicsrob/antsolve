"""Build with ordinary setuptools in a fresh tree and stable file modes."""

import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

if __package__:
    from .release_terms import notice_paths
else:
    from release_terms import notice_paths

ROOT = Path(__file__).resolve().parents[1]
EPOCH = 1797500769


def from_source(source, *, timestamp, log=None):
    """Build inside a disposable, previously populated source directory."""
    # Setuptools copies package data permissions and creates other members
    # under the builder's umask. Both affect the wheel's ZIP directory.
    subprocess.run(
        [
            sys.executable,
            "-I",
            "-c",
            "from setuptools.build_meta import build_wheel; build_wheel('dist')",
        ],
        cwd=source,
        env={**os.environ, "SOURCE_DATE_EPOCH": str(timestamp)},
        umask=0o022 if os.name == "posix" else -1,
        stdout=log,
        stderr=subprocess.STDOUT,
        check=True,
    )
    (wheel,) = (source / "dist").glob("*.whl")
    return wheel


def from_checkout(output, *, root=ROOT, timestamp=EPOCH, log=None):
    """Use the same fresh package inputs for release and compatibility builds."""
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=output) as work:
        source = Path(work)
        shutil.copytree(
            root / "antsolve", source / "antsolve", ignore=shutil.ignore_patterns("__pycache__")
        )
        for name in (
            "pyproject.toml",
            "MANIFEST.in",
            "README.md",
            "docs/package.md",
            *sorted(notice_paths(root)),
        ):
            dest = source / name
            dest.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root / name, dest)
        for path in source.rglob("*"):
            if path.is_file():
                path.chmod(0o644)
        wheel = from_source(source, timestamp=timestamp, log=log)
        return wheel.replace(output / wheel.name)


if __name__ == "__main__":
    from_checkout(Path(sys.argv[1]), timestamp=int(os.environ.get("SOURCE_DATE_EPOCH", EPOCH)))
