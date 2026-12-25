"""Check the platform-independent wheel with no source checkout on sys.path."""

from email.parser import BytesParser
import base64
import csv
from hashlib import sha256
import os
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile

if __package__:
    from .release_terms import notice_paths, verify_headers
else:
    from release_terms import notice_paths, verify_headers

ROOT = Path(__file__).resolve().parents[1]

# The optional surface solver ships source code only. Keep an explicit
# inventory so a stale shared library or stray prototype fails verification.
SURFACE_SOURCES = (
    "antsolve/solvers/joint/_cap.hpp",
    "antsolve/solvers/joint/_cap_pair.cpp",
    "antsolve/solvers/joint/_cap_ring.hpp",
    "antsolve/solvers/joint/_cap_self.cpp",
    "antsolve/solvers/joint/_cap_side.cpp",
    "antsolve/solvers/joint/_coupling.cpp",
    "antsolve/solvers/joint/_curved.cpp",
    "antsolve/solvers/joint/_curved.hpp",
    "antsolve/solvers/joint/_fields.cpp",
    "antsolve/solvers/joint/_ground_modes.cpp",
    "antsolve/solvers/joint/_integrals.cpp",
    "antsolve/solvers/joint/_mixed.cpp",
    "antsolve/solvers/joint/_radial.hpp",
    "antsolve/solvers/joint/_round_fields.cpp",
    "antsolve/solvers/joint/_separated.hpp",
    "antsolve/solvers/joint/_shell.cpp",
    "antsolve/solvers/joint/_shell_pair.cpp",
    "antsolve/solvers/joint/_swept.hpp",
    "antsolve/solvers/joint/_triangles.hpp",
    "antsolve/solvers/joint/_tube_pair.hpp",
)


def verify_requirements(requirements):
    """Check the supported versions independently of the packaging configuration."""
    # Setuptools can reorder comma-separated constraints and add spaces.
    actual = []
    for requirement in requirements:
        match = re.fullmatch(r"(numpy|torch) *(.+)", requirement.strip(), re.IGNORECASE)
        if not match:
            raise ValueError(f"unexpected dependency {requirement!r}")
        bounds = sorted(part.strip() for part in match[2].split(","))
        actual.append((match[1].lower(), bounds))
    if sorted(actual) != [("numpy", ["<3", ">=2.2"]), ("torch", ["<3", ">=2.6"])]:
        raise ValueError(f"unexpected dependency bounds {requirements}")


def verify_metadata(data):
    """Compare the wheel and both source metadata records to the same release contract."""
    version_file = (ROOT / "antsolve/_version.py").read_text("utf-8")
    (version,) = re.findall(r'^__version__ = "([^"]+)"$', version_file, re.MULTILINE)
    headers = BytesParser().parsebytes(data)
    for key, expected in (
        ("Name", "antsolve"),
        ("Version", version),
        ("Requires-Python", ">=3.10"),
        ("Description-Content-Type", "text/markdown"),
    ):
        if headers.get_all(key) != [expected]:
            raise ValueError(f"expected {key} {expected!r}, got {headers.get_all(key)!r}")
    verify_requirements(headers.get_all("Requires-Dist", []))
    verify_headers(headers)
    description = (ROOT / "docs/package.md").read_text("utf-8")
    if headers.get_payload(decode=True).decode("utf-8").strip() != description.strip():
        raise ValueError("distribution description differs from the standalone guide")
    return version, description


def verify_entry_points(data):
    if not re.fullmatch(
        rb"\s*\[console_scripts\]\s+antsolve\s*=\s*antsolve\.__main__:main\s*", data
    ):
        raise ValueError("unexpected console entry points")


def verify_tracked(source):
    """Catch local files swept into a package by a wildcard in a Git checkout."""
    if (ROOT / ".git").exists():
        paths = subprocess.check_output(["git", "ls-files", "-z", "--", *sorted(source)], cwd=ROOT)
        untracked = set(source) - set(paths.decode("utf-8").split("\0"))
        if untracked:
            raise ValueError(f"untracked release inputs {sorted(untracked)}")


def verify_contents(path):
    source = {p.relative_to(ROOT).as_posix() for p in (ROOT / "antsolve").rglob("*.py")}
    source.update(SURFACE_SOURCES)
    notices = notice_paths(ROOT)
    verify_tracked(source | notices)
    with zipfile.ZipFile(path) as wheel:
        paths = set(wheel.namelist())
        if len(paths) != len(wheel.namelist()):
            raise ValueError("duplicate wheel member")
        (metadata,) = (p for p in paths if p.endswith(".dist-info/METADATA"))
        info = metadata.rsplit("/", 1)[0] + "/"
        package = {p for p in paths if not p.startswith(info)}
        if package != source or any(wheel.read(p) != (ROOT / p).read_bytes() for p in source):
            raise ValueError("wheel does not match the package source")
        version, description = verify_metadata(wheel.read(metadata))
        if (
            path.name != f"antsolve-{version}-py3-none-any.whl"
            or info != f"antsolve-{version}.dist-info/"
        ):
            raise ValueError("wheel name and distribution metadata disagree")
        expected = {"METADATA", "WHEEL", "entry_points.txt", "top_level.txt", "RECORD"}
        expected.update("licenses/" + name for name in notices)
        if paths - package != {info + name for name in expected}:
            raise ValueError("unexpected wheel metadata files")
        for name in notices:
            if wheel.read(info + "licenses/" + name) != (ROOT / name).read_bytes():
                raise ValueError(f"wheel notice differs from checkout at {name}")
        tags = BytesParser().parsebytes(wheel.read(info + "WHEEL"))
        if tags.get_all("Root-Is-Purelib") != ["true"] or tags.get_all("Tag") != ["py3-none-any"]:
            raise ValueError("expected a pure Python wheel tagged py3-none-any")
        if wheel.read(info + "top_level.txt").strip() != b"antsolve":
            raise ValueError("unexpected top-level package")
        verify_entry_points(wheel.read(info + "entry_points.txt"))
        record = info + "RECORD"
        rows = list(csv.reader(wheel.read(record).decode("utf-8").splitlines()))
        if len(rows) != len(paths) or {p for p, _, _ in rows} != paths:
            raise ValueError("wheel RECORD does not describe its members")
        for name, digest, size in rows:
            data = wheel.read(name)
            fingerprint = base64.urlsafe_b64encode(sha256(data).digest()).rstrip(b"=").decode()
            expected = ("", "") if name == record else ("sha256=" + fingerprint, str(len(data)))
            if (digest, size) != expected:
                raise ValueError(f"wheel RECORD mismatch for {name}")
    return len(source), description


def check(path):
    root = Path(__file__).resolve().parents[1]
    count, description = verify_contents(path)
    # Only run the trusted checkout examples after checking them against the wheel.
    deck_example, design_example = re.findall(r"```python\n(.*?)\n```", description, re.DOTALL)
    # The wheel can also be imported directly as a zip. The
    # subprocess sees installed numerical dependencies and the wheel only.
    decks = [
        (root / path).read_bytes()
        for path in (
            "examples/half.nec",
            "tests/fixtures/free/horizontal_g2.nec",
            "tests/fixtures/public/udel-patch04.nec",
            "tests/fixtures/public/guide06.nec",
            "tests/fixtures/public/guide09.nec",
            "tests/fixtures/public/guide01-04.nec",
            "tests/fixtures/public/guide05.nec",
        )
    ]
    stream = b"".join(deck[: deck.rindex(b"EN")] + b"NX\n" for deck in decks[:-1]) + decks[-1]
    with TemporaryDirectory() as directory:
        completed = subprocess.run(
            [
                sys.executable,
                "-I",
                str(root / "tests/wheel_smoke.py"),
                str(path.resolve()),
                str(root / "tests/fixtures/public"),
                deck_example,
                design_example,
            ],
            input=stream,
            cwd=directory,
            # Wire calculations must work without a compiler, including on first import.
            env={**os.environ, "CXX": str(Path(directory) / "no-compiler")},
            capture_output=True,
            timeout=60,
        )
        if completed.returncode:
            raise ValueError(completed.stderr.decode())
        result = completed.stdout.decode("ascii")
        for expected in (
            f"antsolve {path.name.split('-')[1]}",
            "146 MHz   37.4 +5.2j ohm",
            "6 m   0.2 dBi",
            "12 m   6.3 dBi",
            "+0.58 dB per metre",
            "8.48163E+01 4.80086E+01",
            "SOMMERFELD SOLUTION",
            "4.97710E+01-1.55037E+01",
            "SURFACE PATCH CURRENTS",
            "7.34811E+01 2.24365E+01",
            "-13.709     5.58248E+01 -2.06383E+01",
            "PLANE WAVE    THETA=",
            "RADIATED FIELDS NEAR GROUND",
            "INPUT IMPEDANCE DATA",
            "NORMALIZED RECEIVING PATTERN",
            "1.073E-02 FOR SEGMENTS   65 AND   23",
            "NORMALIZATION FACTOR =     9.75 DB",
            " RUN TIME =",
        ):
            if expected not in result:
                raise ValueError(f"wheel report missing {expected!r}")
        if list(Path(directory).iterdir()):
            raise ValueError("unexpected files during a self-contained solve")
    print(
        f"Verified {count} package files, both package examples and {len(decks) + 3} "
        f"antenna decks from {path}"
    )


if __name__ == "__main__":
    check(Path(sys.argv[1]))
