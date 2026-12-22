"""Brown and Woodward, 60 MHz. Heights are measured from the screen."""

from functools import lru_cache
from itertools import pairwise
import math

from ..paired.native import emit, rows
from .engines import C, HERE, WIRES, Deck, impedance, vertical, zero
from .rods import arguments, axial

DEGREE = C / 60 / 360
PIN = 0.25 * 0.0254 / 2


def observations():
    for item in rows(HERE / "brown.csv"):
        d = float(item["diameter_deg"])
        if item["figure"] == "5":
            # Check x against log ticks at 0.1, 1, 10 degrees. Solid trace only.
            if abs(580 + 258 * math.log10(d) - float(item["x_px"])) > 2:
                raise ValueError("off station")
            a = 180 - (float(item["y_px"]) - 38) * 70 / (840 - 38)
            yield d, round(a, 1), None
            continue
        a = float(item["height_deg"])
        f = a / 240
        r = (615 + 12 * f - float(item["R_px"])) * 200 / 561
        x = (267 - 2 * f - float(item["X_px"])) * 100 / 285
        if item["figure"] == "text":
            if abs(complex(r, x) - (42 - 39.5j)) > 3:
                raise ValueError("text and graph inconsistent")
            r, x = 42, -39.5
        yield (
            d,
            a,
            complex(round(r), round(x, 1) if item["figure"] == "text" else round(x)),
        )


def model(paths, solver, d, a, level):
    radius = d * DEGREE / 2
    if solver == "default":
        z, residual = axial(60, 2 * a * DEGREE, radius, 2 * DEGREE, level, pin=PIN)
        return z / 2, "", residual
    # Keep n fixed within the upper-zero search. The last series has a
    # much wider cylinder. Use about 24 degrees per segment, then halve it.
    count = (
        (12 if level == 1 else 16) if d < 10 else max(1, round((a - 1) / 24)) * level
    )
    deck = Deck(
        (
            vertical(1, 1, 0, DEGREE, PIN),
            vertical(2, count, DEGREE, a * DEGREE, radius),
        ),
        1,
        1,
        1,
        plane=True,
    )
    return impedance(paths, deck, solver, 60), count, ""


def trial(paths, solver, d, a, level):
    @lru_cache(maxsize=200)
    def solve(h):
        return model(paths, solver, d, h, level)

    def record(role, h):
        z, n, residual = solve(h)
        return dict(
            solver=solver,
            level=level,
            diameter=d,
            role=role,
            height=h,
            segments=n,
            R=z.real,
            X=z.imag,
            residual=residual,
        )

    yield record("reading", a)
    if d >= 10 or level == 2 and solver == "default":
        return
    # Check direction, residual and multiplicity. Do not select the crossing
    # nearest the data. If there is no sign change, keep the scan as evidence.
    heights = range(66, 199, 6)
    for h in heights:
        yield record("scan", h)
    for left, right in pairwise(heights):
        if solve(left)[0].imag >= 0 > solve(right)[0].imag:
            root = zero(lambda h: solve(h)[0].imag, left, right, steps=12)
            yield record("crossing", root)


def generate(paths):
    if not paths:
        import torch

        torch.set_num_threads(1)
    for solver in WIRES if paths else ("default",):
        for d, a, _ in observations():
            for level in (1, 2):
                yield from trial(paths, solver, d, a, level)


if __name__ == "__main__":
    emit(generate(arguments()))
