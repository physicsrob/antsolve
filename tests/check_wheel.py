"""Check the platform-independent wheel with no source checkout on sys.path."""

from email.parser import BytesParser
import base64
import csv
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile


# The optional reference solver ships source code only. Keep an explicit
# inventory so a stale shared library or stray prototype fails verification.
SURFACE_SOURCES = (
    "necneo/solvers/joint/_coupling.cpp",
    "necneo/solvers/joint/_curved.cpp",
    "necneo/solvers/joint/_curved.hpp",
    "necneo/solvers/joint/_fields.cpp",
    "necneo/solvers/joint/_ground_modes.cpp",
    "necneo/solvers/joint/_integrals.cpp",
    "necneo/solvers/joint/_mixed.cpp",
    "necneo/solvers/joint/_radial.hpp",
    "necneo/solvers/joint/_round_fields.cpp",
    "necneo/solvers/joint/_separated.hpp",
    "necneo/solvers/joint/_triangles.hpp",
)


def verify_contents(path):
    root = Path(__file__).resolve().parents[1]
    source = {p.relative_to(root).as_posix() for p in (root / "necneo").rglob("*.py")}
    source.update(SURFACE_SOURCES)
    with zipfile.ZipFile(path) as wheel:
        paths = set(wheel.namelist())
        if len(paths) != len(wheel.namelist()):
            raise ValueError("duplicate wheel member")
        (metadata,) = (p for p in paths if p.endswith(".dist-info/METADATA"))
        info = metadata.rsplit("/", 1)[0] + "/"
        package = {p for p in paths if not p.startswith(info)}
        if package != source or any(wheel.read(p) != (root / p).read_bytes() for p in source):
            raise ValueError("wheel does not match the package source")
        headers = BytesParser().parsebytes(wheel.read(metadata))
        version = headers["Version"]
        if (
            headers["Name"] != "nec-neo"
            or path.name != f"nec_neo-{version}-py3-none-any.whl"
            or info != f"nec_neo-{version}.dist-info/"
        ):
            raise ValueError("wheel name and distribution metadata disagree")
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
        deps = headers.get_all("Requires-Dist", [])
        if len(deps) != 2 or {re.split(r"[<>=!~ ]", s, 1)[0].lower() for s in deps} != {
            "torch",
            "numpy",
        }:
            raise ValueError(f"unexpected wheel dependencies {deps}")
        if "nec-neo = necneo.__main__:main" not in wheel.read(info + "entry_points.txt").decode():
            raise ValueError("missing console script")

        description = (root / "docs/package.md").read_text("utf-8")
        if headers.get_payload(decode=True).decode("utf-8").strip() != description.strip():
            raise ValueError("wheel description differs from the standalone guide")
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
            "benchmarks/models/half.nec",
            "benchmarks/models/horizontal_g2.nec",
            "compatibility/models/free/udel-patch04.nec",
            "compatibility/models/free/guide06.nec",
            "compatibility/models/free/guide09.nec",
            "compatibility/models/free/guide01-04.nec",
            "compatibility/models/free/guide05.nec",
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
                str(root / "compatibility/models/free"),
                deck_example,
                design_example,
            ],
            input=stream,
            cwd=directory,
            capture_output=True,
            timeout=60,
        )
        if completed.returncode:
            raise ValueError(completed.stderr.decode())
        result = completed.stdout.decode("ascii")
        for expected in (
            f"nec-neo {path.name.split('-')[1]}",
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
