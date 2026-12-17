"""Check the pure Python wheel in an isolated process with no source checkout on sys.path."""

from email.parser import BytesParser
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile


def check(path):
    root = Path(__file__).resolve().parents[1]
    source = {p.relative_to(root).as_posix() for p in (root / "necneo").rglob("*.py")}
    with zipfile.ZipFile(path) as wheel:
        paths = set(wheel.namelist())
        (metadata,) = (p for p in paths if p.endswith(".dist-info/METADATA"))
        info = metadata.rsplit("/", 1)[0] + "/"
        package = {p for p in paths if not p.startswith(info)}
        if package != source or any(wheel.read(p) != (root / p).read_bytes() for p in source):
            raise ValueError("wheel does not match the package source")
        headers = BytesParser().parsebytes(wheel.read(metadata))
        deps = headers.get_all("Requires-Dist", [])
        if len(deps) != 2 or {re.split(r"[<>=!~ ]", s, 1)[0].lower() for s in deps} != {
            "torch",
            "numpy",
        }:
            raise ValueError(f"unexpected wheel dependencies {deps}")
        if "nec-neo = necneo.__main__:main" not in wheel.read(info + "entry_points.txt").decode():
            raise ValueError("missing console script")

    # A pure Python wheel can also be imported directly as a zip. The
    # subprocess sees installed numerical dependencies and the wheel only.
    code = """
import sys
class BlockResearchImports:
    def find_spec(self, fullname, path=None, target=None):
        if fullname.split('.')[0] in ('experiments','compatibility','PyNEC'):
            raise ImportError(fullname)
sys.meta_path.insert(0, BlockResearchImports())
sys.path.insert(0, sys.argv[1])
import necneo
if not necneo.__file__.startswith(sys.argv[1]):
    raise ImportError(necneo.__file__)
from necneo.__main__ import main
raise SystemExit(main(['-']))
"""
    with TemporaryDirectory() as directory:
        completed = subprocess.run(
            [sys.executable, "-I", "-c", code, str(path.resolve())],
            input=(root / "benchmarks/models/half.nec").read_bytes(),
            cwd=directory,
            capture_output=True,
            timeout=60,
        )
        if completed.returncode:
            raise ValueError(completed.stderr.decode())
        result = completed.stdout.decode("ascii")
        if "8.48163E+01 4.80086E+01" not in result or " RUN TIME =" not in result:
            raise ValueError("bad dipole result")
    print(f"Verified {len(source)} Python files and a dipole run from {path}")


if __name__ == "__main__":
    check(Path(sys.argv[1]))
