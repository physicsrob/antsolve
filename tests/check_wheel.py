"""Check the pure Python wheel in an isolated process with no source checkout on sys.path."""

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


def verify_contents(path):
    root = Path(__file__).resolve().parents[1]
    source = {p.relative_to(root).as_posix() for p in (root / "necneo").rglob("*.py")}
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
    # A pure Python wheel can also be imported directly as a zip. The
    # subprocess sees installed numerical dependencies and the wheel only.
    code = """
import sys
from importlib.metadata import version
from pathlib import Path
from types import ModuleType

class BlockResearchImports:
    def find_spec(self, fullname, path=None, target=None):
        blocked = ("experiments", "compatibility", "PyNEC", "research", "tests", "scipy")
        if fullname.partition(".")[0] in blocked:
            raise ImportError(fullname)
sys.meta_path.insert(0, BlockResearchImports())
sys.path.insert(0, sys.argv[1])
import necneo
if not Path(necneo.__file__).is_relative_to(sys.argv[1]):
    raise ImportError(necneo.__file__)
if version("nec-neo") != necneo.__version__:
    raise ValueError("installed version differs from the distribution")

def example(source):
    # Each block has to work when copied on its own.
    module = ModuleType("example")
    exec(source, vars(module))
    return module

deck = example(sys.argv[3])
if deck.run.solver != "nec2" or deck.result.solver != "nec2" or deck.result.subdivisions != 1:
    raise ValueError("unexpected method on the default deck path")
if abs(deck.impedance-(84.8163+48.0086j))>0.0001:
    raise ValueError("incorrect dipole in standalone guide")
if deck.other.solver != "galerkin" or abs(deck.other.impedances[0]-(84.8731+48.9078j))>0.0001:
    raise ValueError("incorrect Galerkin dipole in standalone guide")
design = example(sys.argv[4])
if design.solution.solver != "nec2" or design.solution.subdivisions != 1:
    raise ValueError("unexpected method on the default design path")
if design.solution.loads or design.solution.load_loss_w.count_nonzero().item():
    raise ValueError("unexpected wire load on the standalone antenna")
import torch
from necneo.design import MeshContactError, SeriesLoad, optimize_mesh
from necneo.design.diagnostics import mesh_change, power_balance

# The first frequency and both elevations are in the deck's theta scan.
torch.testing.assert_close(design.z[0], torch.tensor(deck.impedance, dtype=torch.complex128))
torch.testing.assert_close(design.integrated.impedance_ohm,
                           torch.tensor(deck.other.impedances[0], dtype=torch.complex128))
for method in (necneo.NEC2(), necneo.Galerkin()):
    wires, source = design.dipole(0.50)
    load = SeriesLoad(source.minus, source.plus, resistance_ohm=7.5)
    study = optimize_mesh(
        wires, source, mesh=design.mesh, frequency_hz=299_792_458,
        loads=[load], solve=method.solve, max_solves=4, stability=0.2,
    )
    if not study.met or study.solution.solver != method.name:
        raise ValueError("failed to select a mesh for the loaded antenna")
    expected = deck.impedance if method.name == "nec2" else deck.other.impedances[0]
    torch.testing.assert_close(study.solution.impedance_ohm.item(), expected+7.5)
fields = torch.stack((design.rE_theta, design.rE_phi), dim=-1)
scan, = deck.result.observations
torch.testing.assert_close(fields[0], torch.tensor(scan.values[[90, 60]]))
spot = design.solve(*design.dipole(0.50), mesh=design.mesh, frequency_hz=310e6)
torch.testing.assert_close(design.z[1], spot.impedance_ohm)
components = spot.far_field(azimuth_deg=0, elevation_deg=[0, 30])
torch.testing.assert_close(fields[1], torch.stack(components, dim=-1))

def resistance(length):
    s = design.solve(*design.dipole(length), mesh=design.mesh, frequency_hz=299_792_458)
    return s.impedance_ohm.real

length, h = design.length.item(), 1e-5
difference = (resistance(length + h) - resistance(length - h)) / (2 * h)
torch.testing.assert_close(design.slope, difference, rtol=1e-6, atol=1e-6)
torch.testing.assert_close(design.slope, torch.func.grad(resistance)(design.length.detach()))
def galerkin_resistance(length):
    s = necneo.Galerkin().solve(*design.dipole(length), mesh=design.mesh, frequency_hz=299_792_458)
    return s.impedance_ohm.real

difference = (galerkin_resistance(length + h) - galerkin_resistance(length - h)) / (2 * h)
torch.testing.assert_close(design.other_slope, difference, rtol=1e-6, atol=1e-6)
finer = spot.mesh.subdivide(wire_factor=2, drive_factor=2)
if finer.segment_count != 42 or finer.drive_parts != 2 or not issubclass(MeshContactError, ValueError):
    raise ValueError("unexpected subdivision or contact error type")
again = design.solve(spot.wires, spot.source, mesh=finer, frequency_hz=spot.frequency_hz)
angles = dict(azimuth_deg=0, elevation_deg=[0, 30])
change = mesh_change(spot, again, **angles)
if change.before_mesh is not spot.mesh or change.after_mesh is not finer:
    raise ValueError("mesh comparison lost the cuts")
torch.testing.assert_close(change.frequency_hz, spot.frequency_hz)
torch.testing.assert_close(change.delta_gain, again.gain(**angles) - spot.gain(**angles))
balance = power_balance(design.solution)
torch.testing.assert_close(balance.accepted_w[0].item(), deck.result.solution.accepted)
torch.testing.assert_close(balance.far_w, balance.accepted_w, rtol=1e-3, atol=0)

from necneo.__main__ import main
try:
    main(["--version"])
except SystemExit as exit_status:
    if exit_status.code != 0:
        raise
else:
    raise ValueError("the version flag failed to exit")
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
for name, module in tuple(sys.modules.items()):
    if name.startswith("necneo.") and not Path(module.__file__).is_relative_to(sys.argv[1]):
        raise ImportError(module.__file__)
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
            "Galerkin dR/dL = 543.65 ohm/m",
            "Z = 84.8163+48.0086j ohm, dR/dL = 535.38 ohm/m",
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
        f"Verified {count} Python files, both package examples and {len(decks)+3} "
        f"antenna decks from {path}"
    )


if __name__ == "__main__":
    check(Path(sys.argv[1]))
