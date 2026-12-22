"""Monopole on a PEC cube, compared with the existing secondary measurement data."""

from argparse import ArgumentParser
import csv
from itertools import product
from math import sqrt

import numpy as np

from compatibility.patch_join import CORNERS
from compatibility.validation import score
from experiments.integration.study import LineControl
from antsolve import NEC2

from .controls import collect, write


def measurements():
    with (score.HERE / "evidence" / "box.csv").open() as f:
        for row in csv.DictReader(f):
            yield (
                row["position"],
                int(row["frequency_mhz"]),
                complex(float(row["G_mS_approx"]), float(row["B_mS_approx"])),
            )


def _axis(top, offset):
    if not offset:
        return [(-0.05, 0.05, top)]
    # Preserve the actual wire location and the width of the square contact.
    near = {11: 1, 21: 2}[top]
    left, right = offset - 0.05 / top, offset + 0.05 / top
    return [(-0.05, left, top - 1 - near), (left, right, 1), (right, 0.05, near)]


def _grid(nx, ny, a, b, c):
    def numbers(values):
        return " ".join(f"{x:.9g}" for x in values)

    return [f"SM {nx} {ny} " + numbers((*a, *b)), "SC 0 0 " + numbers(c)]


def _geometry(position, top, segments):
    if not top:
        return ["CE", f"GW 1 {segments} 0 0 0 0 0 .06 .0008"]
    offset = {"center": 0, "corner": 0.0515 / sqrt(2)}[position]
    x = f"{offset:.9g}"
    cards = ["CE", f"GW 1 {segments} {x} {x} .1 {x} {x} .16 .0008"]
    for (x0, x1, nx), (y0, y1, ny) in product(_axis(top, offset), repeat=2):
        cards.extend(_grid(nx, ny, (x0, y0, 0.1), (x1, y0, 0.1), (x1, y1, 0.1)))
    for face in CORNERS[2:]:
        corners = [(a * 0.05, b * 0.05, (1 + c) * 0.05) for a, b, c in face]
        cards.extend(_grid(11, 11, *corners))
    return cards


def deck(position, mhz, top, segments, *, pattern=False):
    cards = _geometry(position, top, segments)
    cards.extend(["GE 1", "GN 1", f"FR 0 1 0 0 {mhz}"])
    if segments == 16:
        # 7.5 mm support, then repeat at half that width on the same matrix.
        cards.extend(["EX 0 1 1 0 .5", "EX 0 1 2 0 .5"])
        if not pattern:
            cards.extend(["XQ", "EX 0 1 1 0 1"])
    else:
        cards.append("EX 0 1 1 0 1")
    cards.extend(["RP 0 73 144 0 0 0 1.25 2.5" if pattern else "XQ", "EN"])
    return "\n".join(cards) + "\n"


def measure(case, methods=(NEC2(), LineControl())):
    (position, mhz, expected), top, segments = case
    text = deck(position, mhz, top, segments)
    rows = []
    for solver in methods:
        results = solver.simulate(text).results
        for result, width in zip(results, (7.5, 3.75) if segments == 16 else (7.5,), strict=True):
            model = result.execution.model
            if len(model.patches) != top**2 + 4 * 11**2 + 3 or len(model.patch_connections) != 1:
                raise ValueError("expected one split patch at the wire base")
            ports = result.solution.ports
            if len(ports) != round(segments * width / 60):
                raise ValueError("wrong drive width")
            y = 1000 * sum(p.current * p.voltage.conjugate() for p in ports)
            z = 1000 / y
            np.testing.assert_allclose(
                y.real, 2000 * result.solution.accepted, rtol=1e-11, atol=1e-11
            )
            rows.append(
                dict(
                    position=position,
                    frequency_mhz=mhz,
                    solver=solver.name,
                    top=top,
                    segments=segments,
                    drive_mm=width,
                    R_ohm=z.real,
                    X_ohm=z.imag,
                    G_mS=y.real,
                    B_mS=y.imag,
                    G_error_mS=(y - expected).real,
                    B_error_mS=(y - expected).imag,
                )
            )
    return rows


def rows(jobs):
    cases = list(product(measurements(), (11, 21), (8, 16)))
    yield from collect(measure, cases, jobs)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=1, help="use one BLAS thread per worker")
    write(rows(parser.parse_args().jobs))
