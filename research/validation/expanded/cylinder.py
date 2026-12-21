"""Independent NEC2DX representation of the closed 20.6 degree cylinder."""

import argparse
from math import cos, pi, sin
from pathlib import Path
import re
from tempfile import TemporaryDirectory

from compatibility.fortran import driver
from experiments.check_reports import input_rows

from ..paired.native import emit, verify
from ..paired.wires import program
from .engines import original, vertical
from .pipes import DEGREE, PIN, observations

RADIUS = 10.3 * DEGREE


def patch(r, az, z, elevation, area):
    phi = az * pi / 180
    vals = (r * cos(phi), r * sin(phi), z, elevation, az, area)
    return "SP 0 0 " + " ".join(f"{v:.8g}" for v in vals)


def disk(z, elevation, rings):
    # SP uses centroid, outward unit normal and area. Split a central cell
    # at the wire junction. Use annular sectors farther out, with comparable
    # radial and tangential sizes. Preserve the exact area of each ring.
    pitch = RADIUS / (rings + 0.5)
    yield patch(0, 0, z, elevation, pi * (pitch / 2) ** 2)
    for j in range(1, rings + 1):
        a, b = (j - 0.5) * pitch, (j + 0.5) * pitch
        count = 4 * round(2 * pi * j / 4)
        t = pi / count
        center = 2 * (b**3 - a**3) / (3 * (b * b - a * a)) * sin(t) / t
        for k in range(count):
            yield patch(
                center, 360 * k / count, z, elevation, pi * (b * b - a * a) / count
            )


def cylinder(a, around, rings):
    start = DEGREE
    length = (a - 1) * DEGREE
    arc = 2 * pi * RADIUS / around
    steps = max(1, round(length / (1.5 * arc)))
    for j in range(steps):
        z = start + (j + 0.5) * length / steps
        for k in range(around):
            yield patch(RADIUS, 360 * k / around, z, 0, arc * length / steps)
    yield from disk(start + length, 90, rings)
    yield from disk(start, -90, rings)


def single(build, a, around, rings, onec=None):
    if not (20 <= a <= 240 and 8 <= around <= 24 and 1 <= rings <= 8):
        raise ValueError("unexpected cylinder")
    cards = list(cylinder(a, around, rings))
    count = len(cards)
    if (
        2 * (count + 3) + 1 > 5000
        or max(map(len, cards)) > 80
        or abs(
            sum(float(s.split()[-1]) for s in cards)
            - 2 * pi * RADIUS * (RADIUS + (a - 1) * DEGREE)
        )
        > 1e-6
    ):
        raise ValueError("check geometry")
    deck = program(
        [
            vertical(1, 1, 0, DEGREE, PIN),
            *cards,
            "GE 1",
            "GN 1",
            "FR 0 1 0 0 60",
            "EX 0 1 1 0 1",
            "XQ",
        ]
    )
    if onec is None:
        with TemporaryDirectory() as td:
            folder = Path(td)
            (folder / "case.nec").write_text(deck, encoding="ascii")
            driver.invoke(build / "nec2dx", driver.INPUT, folder, timeout=90)
            out = (folder / "case.out").read_text(encoding="ascii")
        if "RUN TIME =" not in out or "   EN " not in out:
            raise ValueError(out[-900:])
    else:
        out = original(onec, deck)
    (source,) = input_rows(out)
    if source[:3] != (1, 1, 1):
        raise ValueError("wrong feed")
    # The split at the one wire attachment adds exactly three patches.
    used = re.findall(r"TOTAL PATCHES USED=\s*(\d+)", out)
    if used != [str(count + 3)]:
        raise ValueError(("wire attachment", count, used))
    z = 1 / source[3]
    return dict(
        height=a, around=around, rings=rings, patches=count + 3, R=z.real, X=z.imag
    )


def generate(build, smoke, onec=None):
    verify(build)
    for d, a, _ in observations():
        if d < 10 or smoke and a != 100:
            continue
        for n, rings in ((12, 2), (16, 3)):
            yield single(build, a, n, rings, onec)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("build", type=Path)
    p.add_argument("--onec", type=Path)
    p.add_argument("--smoke", action="store_true")
    args = p.parse_args()
    emit(generate(args.build.resolve(), args.smoke, args.onec))
