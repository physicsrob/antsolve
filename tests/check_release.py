"""Verify a local release, rebuild the wheel and run the guides without the checkout."""

import gzip
from hashlib import sha256
from io import BytesIO
import os
from pathlib import Path, PurePosixPath
import posixpath
import re
import shutil
import subprocess
import sys
import tarfile
from tempfile import TemporaryDirectory
from urllib.parse import unquote, urlsplit

from .build_wheel import from_source
from .release_terms import notice_paths
from .check_wheel import (
    verify_contents,
    verify_entry_points,
    verify_metadata,
    verify_requirements,
    verify_tracked,
)

ROOT = Path(__file__).resolve().parents[1]
INSTALLED_DRIVERS = (
    "test_readme.py",
    "test_release_examples.py",
    "test_yagi_optimizer.py",
    "test_yagi_rejection.py",
    "test_yagi_tolerances.py",
    "test_design_selection.py",
)
GENERATED = {
    "PKG-INFO",
    "setup.cfg",
    "antsolve.egg-info/PKG-INFO",
    "antsolve.egg-info/SOURCES.txt",
    "antsolve.egg-info/dependency_links.txt",
    "antsolve.egg-info/entry_points.txt",
    "antsolve.egg-info/requires.txt",
    "antsolve.egg-info/top_level.txt",
}


def sources():
    """Include the library, guides, runnable examples and the named antenna inputs."""
    patterns = (
        "README.md",
        "ARCHITECTURE.md",
        "CHANGELOG.md",
        "CITATION.cff",
        "pyproject.toml",
        "MANIFEST.in",
        "antsolve/**/*.py",
        "docs/*.md",
        "docs/Antsolve-antenna-accuracy.pdf",
        "docs/figures/validation-box-admittance.svg",
        "docs/figures/validation-broadband-dipole.svg",
        "docs/figures/validation-calibration-tank.svg",
        "docs/figures/validation-cylinder-gap.svg",
        "docs/figures/validation-cylinder-height.svg",
        "docs/figures/validation-disk-grid.svg",
        "docs/figures/validation-elevated-radials.svg",
        "docs/figures/validation-height-scan.svg",
        "docs/figures/validation-insulated-square-loop.svg",
        "docs/figures/validation-loaded-loop.svg",
        "docs/figures/validation-parallel-rods.svg",
        "docs/figures/validation-partial-sleeve.svg",
        "docs/figures/dipole.svg",
        "docs/figures/place_block.svg",
        "docs/figures/clearance.svg",
        "docs/figures/mast-height.svg",
        "docs/figures/roof-routes.svg",
        "docs/figures/shield-current.svg",
        "docs/figures/how-it-works.svg",
        "docs/figures/yagi-sector.svg",
        "docs/figures/feeder-current.svg",
        "docs/figures/feeder-current-narrow.svg",
        "docs/figures/wall-current.svg",
        "docs/figures/wall-current-narrow.svg",
        "docs/figures/jacket-comparison.svg",
        "docs/figures/jacket-comparison-narrow.svg",
        "docs/figures/cylinder-feed.svg",
        "docs/figures/cylinder-feed-narrow.svg",
        "docs/figures/cube-scattering.svg",
        "docs/figures/cube-scattering-narrow.svg",
        "docs/figures/sphere-beam.svg",
        "docs/figures/sphere-beam-narrow.svg",
        "docs/figures/dipole-section.svg",
        "docs/figures/coated-dipole.svg",
        "docs/figures/jacket-loading.svg",
        "docs/figures/feeder-wall.svg",
        "docs/figures/insulated-doublet.svg",
        "docs/figures/generate_dipole.py",
        "docs/figures/yagi.svg",
        "docs/figures/yagi-narrow.svg",
        "docs/figures/generate_yagi.py",
        "docs/figures/rejection.svg",
        "docs/figures/rejection-narrow.svg",
        "docs/figures/generate_rejection.py",
        "docs/figures/yagi-mast.svg",
        "docs/figures/yagi-mast-narrow.svg",
        "docs/figures/builds.svg",
        "docs/figures/builds-narrow.svg",
        "docs/figures/generate_builds.py",
        "examples/data/yagi_search.json",
        "examples/data/yagi_default.json",
        "examples/data/yagi_builds.csv",
        "examples/data/yagi_swr.csv",
        "examples/half.nec",
        "examples/half-fixed.nec",
        "examples/README.md",
        "examples/vertical.nec",
        "examples/yagi-original.nec",
        "examples/yagi-trimmed.nec",
        "examples/yagi-dk7zb.nec",
        "examples/yagi-default.nec",
        "examples/yagi-redesign.nec",
        "examples/yagi-robust.nec",
        "examples/yagi-margin.nec",
        "examples/*.py",
    )
    names = notice_paths(ROOT)
    for pattern in patterns:
        paths = list(ROOT.glob(pattern))
        if not paths:
            raise ValueError(f"missing release content {pattern}")
        names.update(p.relative_to(ROOT).as_posix() for p in paths)
    verify_tracked(names)
    return names


def verify_links(files):
    """Resolve local guide links using only files and directories in the source archive."""
    targets = set(files)
    targets.update(parent.as_posix() for name in files for parent in PurePosixPath(name).parents)
    missing = []
    for name, data in files.items():
        if not name.endswith(".md"):
            continue
        page = data.decode("utf-8")
        links = re.findall(r"\]\(\s*([^\s)]+)", page)
        for attr, value in re.findall(r"""\b(srcset|src|href)\s*=\s*["']([^"']+)["']""", page):
            if attr == "srcset":
                links.extend(item.split()[0] for item in value.split(",") if item.strip())
            else:
                links.append(value)
        for link in links:
            url = urlsplit(link)
            if url.scheme or url.netloc or not url.path:
                continue
            target = posixpath.normpath(posixpath.join(posixpath.dirname(name), unquote(url.path)))
            if target not in targets:
                missing.append(f"{name} -> {link}")
    if missing:
        raise ValueError("links outside the source archive:\n" + "\n".join(sorted(missing)))


def verified_files(archive, prefix):
    files = {}
    source = sources()
    allowed = source | GENERATED
    with tarfile.open(fileobj=archive, mode="r:gz") as tar:
        for member in tar:
            if member.isdir():
                continue
            name = member.name.removeprefix(prefix + "/")
            if not member.isfile() or name == member.name or name in files or name not in allowed:
                raise ValueError(f"unexpected archive entry {member.name!r}")
            data = tar.extractfile(member).read()
            if name in source and data != (ROOT / name).read_bytes():
                raise ValueError(f"source archive differs from checkout at {name}")
            files[name] = data
    if missing := allowed - files.keys():
        raise ValueError(f"missing archive entries {sorted(missing)}")
    verify_links(files)
    egg = "antsolve.egg-info/"
    for name in ("PKG-INFO", egg + "PKG-INFO"):
        version, _ = verify_metadata(files[name])
        if prefix != f"antsolve-{version}":
            raise ValueError(f"archive prefix differs from {name}")
    verify_entry_points(files[egg + "entry_points.txt"])
    verify_requirements(files[egg + "requires.txt"].decode("utf-8").splitlines())
    if (
        files[egg + "top_level.txt"].strip() != b"antsolve"
        or files[egg + "dependency_links.txt"].strip()
    ):
        raise ValueError("unexpected package or dependency links in source metadata")
    manifest = files[egg + "SOURCES.txt"].decode("utf-8").splitlines()
    if sorted(manifest) != sorted(allowed - {"PKG-INFO", "setup.cfg"}):
        raise ValueError("source archive manifest does not match its members")
    return files


def normalized_archive(files, prefix, timestamp):
    """Keep file bytes intact. Remove the builder's local account, modes, paths and timestamps."""
    result = BytesIO()
    with gzip.GzipFile(fileobj=result, mode="wb", mtime=timestamp) as out:
        with tarfile.open(fileobj=out, mode="w") as tar:
            for name, data in sorted(files.items()):
                info = tarfile.TarInfo(prefix + "/" + name)
                info.mtime, info.size = timestamp, len(data)
                tar.addfile(info, BytesIO(data))
    return result.getvalue()


def verify_install(wheel, source, scratch):
    target, caller = scratch / "site", scratch / "caller"
    caller.mkdir()
    subprocess.run(
        [
            "uv",
            "--no-cache",
            "pip",
            "install",
            "--offline",
            "--no-deps",
            "--python",
            sys.executable,
            "--target",
            target,
            wheel,
        ],
        cwd=caller,
        check=True,
    )
    console = target / ("Scripts/antsolve.exe" if os.name == "nt" else "bin/antsolve")
    env = {**os.environ, "PYTHONPATH": str(target)}
    for args in ([console], [sys.executable, "-m", "antsolve"]):
        output = subprocess.check_output([*args, "--version"], cwd=caller, text=True, env=env)
        if output.strip() != "antsolve " + wheel.name.split("-")[1]:
            raise ValueError(f"unexpected version {output!r}")
    report = subprocess.check_output(
        [console, source / "examples/vertical.nec"], cwd=caller, env=env
    )
    if b"Antsolve, default solver" not in report or report.count(b"ANTENNA INPUT PARAMETERS") != 3:
        raise ValueError("installed console failed the three-frequency vertical")

    # These tests resolve documentation relative to their own location.
    # Copy only the test drivers. The examples and guides come from the archive.
    drivers = source / "_checks"
    drivers.mkdir()
    for filename in INSTALLED_DRIVERS:
        shutil.copyfile(ROOT / "tests" / filename, drivers / filename)
    code = """
from pathlib import Path
import sys
import unittest
sys.path.insert(0, sys.argv[1])
import antsolve
if not Path(antsolve.__file__).is_relative_to(sys.argv[1]):
    raise ImportError(antsolve.__file__)
suite = unittest.defaultTestLoader.discover(sys.argv[2])
if not suite.countTestCases() or not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
    sys.exit(1)
if "antsolve.solvers.joint._kernels" in sys.modules:
    raise AssertionError("wire examples imported the surface kernels")
if "numba" in sys.modules:
    raise AssertionError("wire examples imported Numba")
"""
    subprocess.run([sys.executable, "-I", "-c", code, target, drivers], cwd=caller, check=True)
    if list(caller.iterdir()):
        raise ValueError("unexpected output in caller's directory")


def verify_pair(wheel):
    """Check the exact pair without needing a historical replay or importing the wheel."""
    prefix = wheel.name.removesuffix("-py3-none-any.whl")
    archive = wheel.with_name(prefix + ".tar.gz")
    sidecar = wheel.with_name(prefix + ".sha256")
    digest = sha256(wheel.read_bytes()).hexdigest()
    archive_digest = sha256(archive.read_bytes()).hexdigest()
    if sidecar.read_text("ascii").splitlines() != [
        f"{digest}  {wheel.name}",
        f"{archive_digest}  {archive.name}",
    ]:
        raise ValueError(f"{sidecar.name} does not match both artifacts")
    package, _ = verify_contents(wheel)
    with archive.open("rb") as stream:
        files = verified_files(stream, prefix)
    return dict(
        wheel_sha256=digest, sdist_sha256=archive_digest, package=package, archive=len(files)
    )


def check(wheel):
    verify_contents(wheel)
    prefix = wheel.name.removesuffix("-py3-none-any.whl")
    archive = wheel.with_name(prefix + ".tar.gz")
    with archive.open("rb") as stream:
        files = verified_files(stream, prefix)
    normalized = normalized_archive(files, prefix, int(os.environ["SOURCE_DATE_EPOCH"]))
    with TemporaryDirectory() as folder:
        scratch = Path(folder)
        # Reopen the actual bytes that will be released. Write only verified regular files.
        if verified_files(BytesIO(normalized), prefix) != files:
            raise ValueError("normalization changed archive contents")
        source = scratch / prefix
        for name, data in files.items():
            path = source / name
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
            path.chmod(0o644)
        with (scratch / "build.log").open("w+b") as log:
            try:
                rebuilt = from_source(
                    source, timestamp=int(os.environ["SOURCE_DATE_EPOCH"]), log=log
                )
            except subprocess.CalledProcessError:
                log.seek(0)
                print(log.read().decode(errors="replace"), file=sys.stderr)
                raise
        if rebuilt.name != wheel.name or rebuilt.read_bytes() != wheel.read_bytes():
            raise ValueError("wheel rebuilt from the source distribution differs")
        verify_install(wheel, source, scratch)
    archive.write_bytes(normalized)
    checksums = "".join(
        f"{sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in (wheel, archive)
    )
    wheel.with_name(prefix + ".sha256").write_text(checksums, encoding="ascii")
    print(f"Verified {len(files)} source archive files and an identical wheel rebuild")
    print(checksums, end="")


if __name__ == "__main__":
    check(Path(sys.argv[1]).resolve())
