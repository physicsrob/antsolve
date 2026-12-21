"""One-port experiments with the original NEC-2 and OpenNEC executables."""

from dataclasses import dataclass
from functools import lru_cache
import math
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from experiments.check_reports import input_rows

from ..paired.native import run, verify, wire
from ..paired.wires import program

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[2] / "experiments/lab"
WIRES = ("nec2", "ek", "opennec")
C = 299.8  # Mm/s in NEC


@dataclass(frozen=True)
class Deck:
    metal: tuple
    tag: int
    index: int
    absolute: int
    covers: tuple = ()
    plane: bool = False

    def render(self, solver, mhz):
        if solver not in WIRES:
            raise ValueError(solver)
        return program(
            [
                *self.metal,
                *(("GE 1", "GN 1") if self.plane else ("GE 0",)),
                f"FR 0 1 0 0 {mhz:.10g}",
                *(("EK 0",) if solver == "ek" else ()),
                *(self.covers if solver == "opennec" else ()),
                f"EX 0 {self.tag} {self.index} 0 1 0",
                "XQ",
            ]
        )


def cover(tag, count, eps, outer):
    """OpenNEC LD type 7 accepts relative permittivity and outer radius (m)."""
    return f"LD 7 {tag} 1 {count} {eps:.10g} {outer:.10g}"


def vertical(tag, count, z0, z1, radius):
    return wire(tag, count, (0, 0, z0), (0, 0, z1), radius)


@lru_cache(maxsize=1)
def check_build(build, onec):
    verify(build)
    check = subprocess.run([onec, "-v"], capture_output=True, check=True, timeout=5)
    if b"onec 2.5.1" not in check.stdout + check.stderr:
        raise RuntimeError("expected OpenNEC 2.5.1")


def original(onec, text):
    """Run our generated decks in isolation using OpenNEC's original backend."""
    with TemporaryDirectory() as temp:
        path = Path(temp)
        (path / "model.nec").write_text(text, encoding="ascii")
        proc = subprocess.run(
            [onec.resolve(), "-f", "original", "model.nec", "model.out"],
            cwd=path,
            capture_output=True,
            timeout=15,
        )
        if proc.returncode or not (path / "model.out").is_file():
            raise RuntimeError((text, proc.stdout, proc.stderr))
        report = (path / "model.out").read_text()
    if "onec 2.5.1" not in report or report.count("ANTENNA INPUT PARAMETERS") != 1:
        raise RuntimeError((text, report[-1200:]))
    return report


def impedance(paths, deck, solver, mhz):
    build, onec = paths
    check_build(build, onec)
    text = deck.render(solver, mhz)
    report = original(onec, text) if solver == "opennec" else run(build, [text])
    data = list(input_rows(report))
    if len(data) != 1 or data[0][:3] != (deck.tag, deck.absolute, 1):
        raise ValueError((text, data, report[-1600:]))
    # Keep negative resistances and other finite failures visible.
    z = 1 / data[0][3]
    if not math.isfinite(abs(z)):
        raise ValueError((text, z))
    return z


def zero(value, lo, hi, steps=13):
    """Descending zero, verified to lie inside the interval."""
    y0, y1 = value(lo), value(hi)
    if not y0 >= 0 >= y1:
        raise ValueError((lo, hi, y0, y1))
    for _ in range(steps):
        mid = (lo + hi) / 2
        if value(mid) >= 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2
