"""Native NEC2DX check of the nominal, single-segment feed on the measured box."""

from argparse import ArgumentParser
import cmath
from pathlib import Path
from tempfile import TemporaryDirectory

from compatibility.fortran import driver
from experiments.check_reports import input_rows
from experiments.solvers.validation.cube import deck, measurements
from .native import ROOT, emit, rows, verify


def single(build, folder, pos, mhz):
    # The general reference runner accepts only wires. Generate just this
    # closed box, including four sides and the top above a perfect plane.
    text = deck(pos, mhz, 11, 8)
    cells = 0
    for line in text.splitlines():
        if len(line) > 80 or line[:2] not in (
            "CE",
            "GW",
            "SM",
            "SC",
            "GE",
            "GN",
            "FR",
            "EX",
            "XQ",
            "EN",
        ):
            raise ValueError("unexpected cube card")
        if line.startswith("SM "):
            _, x, y, *rest = line.split()
            cells += int(x) * int(y)
    if cells != 605 or text.count("EX ") != 1 or text.count("GW ") != 1:
        raise ValueError("expected the 11 by 11 top, 8 wire segments and one drive")
    # 605 requested patches plus 3 after the split, and 8 segments.
    # 1224 unknowns, below NEC2DX's 5000 in-core limit.
    (folder / "case.nec").write_text(text, encoding="ascii")
    driver.invoke(build / "nec2dx", driver.INPUT, folder, timeout=90)
    out = (folder / "case.out").read_text(encoding="ascii")
    if "RUN TIME =" not in out or "   EN " not in out:
        raise ValueError("incomplete listing")
    (source,) = input_rows(out)
    if source[:3] != (1, 1, 1):
        raise ValueError("wrong source")
    return 1000 * source[3]


def replay(build, smoke):
    saved = {
        (r["position"], int(r["frequency_mhz"])): complex(
            float(r["G_mS"]), float(r["B_mS"])
        )
        for r in rows(ROOT / "experiments/solvers/validation/evidence/cube.csv")
        if r["top"] == "11" and r["segments"] == "8" and r["solver"] == "nec2"
    }
    for pos, freq, _ in measurements():
        if smoke and (pos, freq) != ("center", 1140):
            continue
        with TemporaryDirectory() as td:
            y = single(build, Path(td), pos, freq)
        if not cmath.isclose(y, saved[pos, freq], rel_tol=1e-5):
            raise ValueError(f"{pos} {freq} MHz, printed {y}, saved {saved[pos, freq]}")
        yield dict(position=pos, frequency_mhz=freq, G_mS=y.real, B_mS=y.imag)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("build", type=Path)
    p.add_argument("--smoke", action="store_true")
    args = p.parse_args()
    verify(args.build)
    emit(replay(args.build.resolve(), args.smoke))
