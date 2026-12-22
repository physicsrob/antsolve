"""The 3,000-segment research case can exceed 120 s of thermally throttled wall time."""

from math import isfinite
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory

from compatibility.fortran import driver
from experiments.check_reports import input_rows

from ..expanded.engines import check_build
from ..monopole.grid import fortran_cards, power
from ..paired.wires import pattern


def large_grid(paths, solver, deck, f):
    """Same decks and integrals as monopole.grid.solve, with a local 480 s allowance."""
    build, onec = paths
    check_build(build, onec)
    cards = deck.render(solver, f).replace("\nXQ\n", "\nRP 0 121 21 0 0 0 1.5 2.25\n")
    with TemporaryDirectory() as tmp:
        p = Path(tmp)
        if solver == "nec2":
            data, ground = driver.prepare(
                fortran_cards(cards).encode("ascii"), driver.DX, native_capacity=True
            )
            if ground:
                raise ValueError("expected a screen in free space")
            (p / "case.nec").write_bytes(data)
            driver.invoke(build.resolve() / driver.DX.solver, driver.INPUT, p, timeout=480)
            listing = (p / "case.out").read_text(encoding="ascii")
            if not re.search(r"(?m)^ \*+ DATA CARD NO\.\s*\d+\s+EN\s", listing) or not re.search(
                r"(?m)^ RUN TIME =\s*\d+\.\d+\s*\Z", listing
            ):
                raise ValueError("incomplete NEC2DX report")
        elif solver == "opennec":
            (p / "disk.nec").write_text(cards, encoding="ascii")
            subprocess.run(
                [onec.resolve(), "-f", "original", "disk.nec", "disk.out"],
                cwd=p,
                capture_output=True,
                check=True,
                timeout=480,
            )
            listing = (p / "disk.out").read_text()
            if "onec 2.5.1" not in listing:
                raise ValueError("missing OpenNEC identification")
        else:
            raise ValueError(solver)
    data = list(input_rows(listing))
    if len(data) != 1 or data[0][:3] != (1, 1, 1):
        raise ValueError("missing or shifted feed record")
    z = 1 / data[0][3]
    if not isfinite(abs(z)):
        raise ValueError("nonfinite impedance")
    gain = pattern(listing, ((1.5 * i, 2.25 * j) for i in range(121) for j in range(21)))
    return z, power(gain), power(gain, 2)
