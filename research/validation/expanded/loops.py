"""Two distinct Ohio State square loops. One has a block, one has a jacket."""

from itertools import pairwise

from ..paired.native import emit, rows, wire
from .engines import C, HERE, LAB, WIRES, Deck, cover, impedance, zero
from .rods import OSU, SLEEVE, WIRE, arguments

BLOCK = 12.09 * 0.0254


def square(perimeter, radius, span, covered, cuts):
    h, g = perimeter / 8, span / 2
    points = [
        (h, 0, -g),
        (h, 0, g),
        (h, 0, h),
        (-h, 0, h),
        (-h, 0, -h),
        (h, 0, -h),
        (h, 0, -g),
    ]
    n = round(cuts * (h - g) / (2 * h))
    counts = (1, n, cuts, cuts, cuts, n)
    return Deck(
        tuple(
            wire(i, count, a, b, radius)
            for i, ((a, b), count) in enumerate(
                zip(pairwise(points), counts, strict=True), 1
            )
        ),
        1,
        1,
        1,
        tuple(cover(i, count, 2.3, SLEEVE) for i, count in enumerate(counts, 1))
        if covered
        else (),
    )


def block_x():
    for r in rows(HERE.parent / "loop/samples.csv"):
        yield r["load"], r["plot"], float(r["perimeter_over_wavelength"])


def coated_x():
    for dot in rows(LAB / "independent/landmarks.csv"):
        if dot["figure"] in ("6", "7") and dot["source"] == "OSU":
            yield "jacket", dot["component"], float(dot["x"])


def solve(paths, coated, solver, cuts):
    if coated:
        deck = square(OSU, WIRE, 0.002, True, cuts)
        size, samples = OSU, coated_x()
    else:
        deck = square(BLOCK, 0.016 * 0.0254, 0.0254 / 8, False, cuts)
        size, samples = BLOCK, block_x()

    def admittance(x):
        return 1000 / impedance(paths, deck, solver, x * C / size)

    def entry(load, quantity, x):
        y = admittance(x)
        return dict(
            inches=8 if coated else 12.09,
            solver=solver,
            cuts=cuts,
            load=load,
            quantity=quantity,
            x=x,
            G_mS=y.real,
            B_mS=y.imag,
        )

    for load, quantity, x in samples:
        yield entry(load, quantity, x)
    x = zero(lambda x: admittance(x).imag, 0.84, 1.21)
    yield entry("jacket" if coated else "empty", "zero", x)


def generate(paths):
    if not paths:
        raise ValueError("use --native BUILD ONEC")
    for solver in WIRES:
        for n in (16, 24):
            for coated in (False, True):
                yield from solve(paths, coated, solver, n)


if __name__ == "__main__":
    emit(generate(arguments()))
