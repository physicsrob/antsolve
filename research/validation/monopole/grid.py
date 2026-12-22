"""Finite conducting disks represented by connected square wire meshes."""

import argparse
from collections import Counter
from math import ceil, isfinite, pi, sin
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from compatibility.fortran import driver
from experiments.check_reports import input_rows

from ..expanded.engines import C, Deck, check_build, vertical
from ..paired.native import emit, rows, wire
from ..paired.wires import pattern

HERE = Path(__file__).resolve().parent


def resolution(r, f, level):
    """Roughly eight or ten cells per wavelength, with a minimum radius in cells."""
    return max((4, 6)[level - 1], ceil((8, 10)[level - 1] * r * f / C - 1e-10))


def network(n, depth, *, square=False):
    """Use integral coordinates so every boundary between cells is conforming."""
    cells = []
    edges = set()

    def add(x, y, pitch):
        if pitch > 1 and x in (-pitch, 0) and y in (-pitch, 0):
            half = pitch // 2
            for i in (x, x + half):
                for j in (y, y + half):
                    add(i, j, half)
            return
        cells.append(pitch * pitch)
        for dy in (0, pitch):
            edges.add(((x, y + dy), (x + pitch, y + dy)))
        for dx in (0, pitch):
            edges.add(((x + dx, y), (x + dx, y + pitch)))

    scale = 2**depth
    for i in range(-n, n):
        for j in range(-n, n):
            if square or (2 * i + 1) ** 2 + (2 * j + 1) ** 2 <= (2 * n) ** 2:
                add(i * scale, j * scale, scale)
    # At a 2:1 transition the two shorter sides are already present.
    # Suppress the overlapping longer edge, even when another split
    # introduced a node in the perpendicular direction.
    vertices = {point for edge in edges for point in edge}
    segments = set()
    for a, b in edges:
        mid = tuple((x + y) / 2 for x, y in zip(a, b))
        if mid not in vertices:
            segments.add((a, b))
        elif (a, mid) not in edges or (mid, b) not in edges:
            raise ValueError("incomplete transition")
    degrees = Counter(v for edge in segments for v in edge)
    if len(segments) - len(vertices) + 1 != len(cells) or degrees[0, 0] != 4:
        raise ValueError("unexpected wire grid topology")
    area = sum(cells) / (2 * n * scale) ** 2
    return sorted(segments), area if square else area * 4 / pi


def screen(r, f, rod, level, *, square=False):
    """Mesh the return conductor, with a common refinement rule at the feed."""
    n = resolution(r, f, level)
    depth = 0
    while r / (resolution(r, f, 1) * 2**depth) > 4 * pi * rod:
        depth += 1
    edges, area_ratio = network(n, depth, square=square)
    unit = r / (n * 2**depth)

    def xyz(v):
        return (v[0] * unit, v[1] * unit, 0)

    wires = []
    for a, b in edges:
        pitch = unit * max(b[0] - a[0], b[1] - a[1])
        wires.append(wire(2, 1, xyz(a), xyz(b), pitch / (2 * pi)))
    return tuple(wires), n, depth, area_ratio


def grid(r, f, rod, height, level):
    wires, n, depth, ratio = screen(r, f, rod, level)
    return Deck((vertical(1, 15, 0, height, rod), *wires), 1, 1, 1), n, depth, ratio


def power(gain, stride=1):
    """Integrate power gain over a symmetry sector and divide by its solid angle."""
    nt, np = 120 // stride, 20 // stride

    def weights(n):
        for i in range(n + 1):
            yield i, (1 if i in (0, n) else 4 if i % 2 else 2) / (3 * n)

    return (
        pi
        / 2
        * sum(
            wt * wp * sin(pi * i / nt) * 10 ** (gain[180 * i / nt, 45 * j / np] / 10)
            for i, wt in weights(nt)
            for j, wp in weights(np)
        )
    )


def fortran_cards(cards):
    """Fit the DX reader while keeping shared vertices identical across the whole deck."""
    if all(len(line) <= 79 for line in cards.splitlines()):
        return cards
    out = []
    for line in cards.splitlines():
        if line.startswith("GW "):
            fields = line.split()
            line = " ".join(fields[:3] + [f"{float(s):.7g}" for s in fields[3:]])
        if len(line) > 79:
            raise ValueError("deck exceeds NEC-2 card width")
        out.append(line)
    return "\n".join(out) + "\n"


def solve(paths, solver, deck, f):
    build, onec = paths
    check_build(build, onec)
    cards = deck.render(solver, f).replace("\nXQ\n", "\nRP 0 121 21 0 0 0 1.5 2.25\n")
    with TemporaryDirectory() as tmp:
        p = Path(tmp)
        if solver == "nec2":
            listing = driver.execute(
                build,
                p / "run",
                driver.DX,
                fortran_cards(cards).encode("ascii"),
                native_capacity=True,
            )
        elif solver == "opennec":
            (p / "disk.nec").write_text(cards, encoding="ascii")
            subprocess.run(
                [onec.resolve(), "-f", "original", "disk.nec", "disk.out"],
                cwd=p,
                capture_output=True,
                check=True,
                timeout=120,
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


def generate(paths, inputs, levels=(1, 2), solvers=("nec2", "opennec")):
    for row in inputs:
        r, height, rod = [float(row[k]) / 1000 for k in ("disk_mm", "length_mm", "radius_mm")]
        f = float(row["table_MHz"])
        for level in levels:
            deck, n, depth, area_ratio = grid(r, f, rod, height, level)
            segments = len(deck.metal) - 1 + 15
            for name in solvers:
                z, resolved, sparse = solve(paths, name, deck, f)
                yield dict(
                    OSF_id=row["OSF_id"],
                    solver=name,
                    MHz=f,
                    level=level,
                    steps=n,
                    depth=depth,
                    segments=segments,
                    area_ratio=area_ratio,
                    R_ohm=z.real,
                    X_ohm=z.imag,
                    power_ratio=resolved,
                    coarse_power_ratio=sparse,
                )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--native", required=True, nargs=2, type=Path, metavar=("BUILD", "ONEC"))
    cli.add_argument("--index", nargs="+", type=int, choices=range(1, 15), default=range(1, 15))
    cli.add_argument("--level", nargs="+", type=int, choices=(1, 2), default=(1, 2))
    cli.add_argument(
        "--solver", nargs="+", choices=("nec2", "opennec"), default=("nec2", "opennec")
    )
    args = cli.parse_args()
    inputs = rows(HERE / "reserve.csv")
    emit(generate(args.native, [inputs[i - 1] for i in args.index], args.level, args.solver))
