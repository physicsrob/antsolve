"""Check the pure Python wheel in an isolated process with no source checkout on sys.path."""

from email.parser import BytesParser
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import zipfile


def verify_contents(path):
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

        description = (root / "docs/package.md").read_text("utf-8")
        if headers.get_payload(decode=True).decode("utf-8").strip() != description.strip():
            raise ValueError("wheel description differs from the standalone guide")
    return len(source), description


def check(path):
    root = Path(__file__).resolve().parents[1]
    count, description = verify_contents(path)
    # Only run the trusted checkout example after checking it against the wheel.
    (example,) = re.findall(r"```python\n(.*?)\n```", description, re.DOTALL)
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
"""
    code += example + """
if abs(impedance-(84.8163+48.0086j))>0.0001:
    raise ValueError("incorrect dipole in standalone guide")
from necneo.__main__ import main
from pathlib import Path
public = Path(sys.argv[2])
program = necneo.parse_program((public.parents[2]/"benchmarks/models/half.nec").read_bytes())
plan = necneo.wire_plan(program)
*_, (a, b, c) = plan.solve()
if abs(1/(a+c)[plan.feeds[0]].item()-(84.8163+48.0086j))>0.0001:
    raise ValueError("incorrect tensor-plan feed")
screen = (public/"guide10.nec").read_bytes()
run = necneo.simulate(screen)
saved = necneo.read_green(run.artifacts["NGF2D.NEC"],dialect="free")
resume = necneo.simulate(screen.split(b"NX\\n")[1],green=saved)
for solved in (run, resume):
    result, = solved.results
    if result.added_unknowns != 12 or abs(result.impedances[0]-(93.27387+18.9954j))>0.0001:
        raise ValueError("wrong saved-system continuation")
plot = necneo.simulate((public/"funet-ra10.nec").read_bytes())
if len(plot.artifacts["PLTDAT.NEC"].splitlines()) != 362:
    raise ValueError("missing plot rows")
boom = necneo.simulate((public/"funet-tonna.nec").read_bytes())
if len(boom.results[0].solution.currents)!=361 or abs(boom.results[0].impedances[0]-(11.7143-16.3378j))>0.0001:
    raise ValueError("incorrect boom junctions")
raise SystemExit(main(['-']))
"""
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
                "-c",
                code,
                str(path.resolve()),
                str(root / "compatibility/models/free"),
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
        f"Verified {count} Python files, the package example and {len(decks)+3} antenna decks from {path}"
    )


if __name__ == "__main__":
    check(Path(sys.argv[1]))
