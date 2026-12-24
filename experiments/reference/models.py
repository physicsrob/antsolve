"""Wire-only benchmarks. Coordinates in m, frequency in MHz, tags one-based.

Published cases use L. B. Cebik's "Appreciating EK" (W4RNL) and the
NEC-2 User's Guide by Burke and Poggio. Each generated deck cites its source.
https://antenna2.github.io/cebik/content/amod/amod81.html
https://nec2.org/part_3/toc.html
"""

from dataclasses import dataclass, replace
from math import cos, pi, sin
from pathlib import Path

import numpy as np

from ..deck_credits import benchmark

ROOT = Path(__file__).resolve().parents[2]
RESULTS = ROOT / "benchmarks/results"
MODELS = ROOT / "benchmarks/models"
F = 299.792458


@dataclass(frozen=True)
class Wire:
    tag: int
    n: int
    a: tuple
    b: tuple
    radius: float = 0.001


@dataclass(frozen=True)
class Model:
    wires: tuple
    sources: tuple  # (tag, local segment, complex voltage)
    f: float = F
    ground: int = -1
    loads: tuple = ()
    ek: bool = False
    soil: tuple = (13.0, 0.005)

    @property
    def n(self):
        return sum(w.n for w in self.wires)

    def cards(self):
        for w in self.wires:
            yield ("GW", w.tag, w.n, *w.a, *w.b, w.radius)
        yield ("GE", int(self.ground != -1))
        if self.ek:
            yield ("EK", 0)
        for load in self.loads:
            yield ("LD", *load)
        if self.ground != -1:
            yield ("GN", self.ground, 0, 0, 0, *(self.soil if self.ground != 1 else (0, 0)))
        yield ("FR", 0, 1, 0, 0, self.f, 0)
        for tag, i, v in self.sources:
            yield ("EX", 0, tag, i, 0, v.real, v.imag)
        yield ("RP", 0, 61 if self.ground == -1 else 31, 60, 0, 0, 0, 3, 6)
        yield ("EN",)

    def deck(self, name, style="free"):
        from .deck import fixed, free_records

        lines = {"free": free_records(self.cards()), "fixed": map(fixed, self.cards())}[style]
        return benchmark(name) + f"CM {name}\nCE\n" + "".join(line + "\n" for line in lines)


def dipole(n=21, length=0.5, radius=0.001, feed=None, offset=0.0):
    return Model(
        (Wire(1, n, (offset, 0, -length / 2), (offset, 0, length / 2), radius),),
        ((1, feed or (n + 1) // 2, 1.0),),
    )


def corpus():
    yield from published()
    base = dipole()
    for ground in (0, 1):
        yield (
            f"manual3_g{ground}",
            Model(
                (Wire(1, 9, (0, 0, 2), (0, 0, 7), 0.3),),
                ((1, 5, 1.0),),
                30.0,
                ground,
                ek=True,
                soil=(6.0, 0.001),
            ),
        )
    yield "manual1_unloaded", replace(dipole(7), f=299.8)
    yield "manual1_loaded", replace(dipole(7), f=299.8, loads=((0, 1, 4, 4, 10, 3e-9, 5.3e-11),))
    yield "short", dipole(11, 0.08, 0.00025)
    yield "half", base
    yield "off_center", dipole(feed=5)
    yield "thick_ek", replace(dipole(radius=0.015), ek=True)
    yield "loaded", replace(base, loads=((0, 1, 11, 11, 12, 5e-9, 0),))
    yield "copper", replace(base, loads=((5, 1, 0, 0, 5.8e7, 0, 0),))
    yield (
        "bend",
        Model(
            (Wire(1, 10, (0, 0, -0.25), (0, 0, 0)), Wire(2, 10, (0, 0, 0), (0.25, 0, 0))),
            ((1, 10, 1.0),),
        ),
    )
    yield (
        "inverted_v",
        Model(
            tuple(Wire(i, 17, (0, 0, 10), (x, 0, 3), 0.000645) for i, x in enumerate((-15, 15), 1)),
            ((1, 1, 1.0),),
            3.8,
            1,
        ),
    )
    yield "monopole", Model((Wire(1, 11, (0, 0, 0), (0, 0, 0.25)),), ((1, 1, 1.0),), F, 1)
    for ground in (0, 1, 2):
        yield (
            f"horizontal_g{ground}",
            Model((Wire(1, 41, (-10, 0, 4), (10, 0, 4)),), ((1, 21, 1.0),), 7.15, ground),
        )
    for name, lengths in (("pair", (0.5, 0.5)), ("yagi", (0.52, 0.49, 0.45))):
        wires = tuple(
            Wire(i + 1, 21, (i * 0.2, 0, -L / 2), (i * 0.2, 0, L / 2))
            for i, L in enumerate(lengths)
        )
        yield name, Model(wires, ((2, 11, 1.0),))
        if name == "pair":
            yield "phased", Model(wires, ((1, 11, 1.0), (2, 11, 1j)))
    yield (
        "grid",
        Model(
            tuple(
                Wire(i + 1, 1, (x, y, 1), (x + 0.1, y, 1))
                for i, (x, y) in enumerate(((-0.1, 0), (0, 0)))
            )
            + (Wire(3, 1, (0, -0.1, 1), (0, 0, 1)), Wire(4, 1, (0, 0, 1), (0, 0.1, 1))),
            ((1, 1, 1.0),),
        ),
    )
    # Cross-polarized pair, oblique test, symmetric loops and a symmetric fan.
    yield (
        "crossed",
        Model(
            (
                Wire(1, 21, (-0.25, 0, 0), (0.25, 0, 0)),
                Wire(2, 21, (0, -0.25, 0.02), (0, 0.25, 0.02)),
            ),
            ((1, 11, 1.0), (2, 11, 1j)),
        ),
    )
    yield (
        "skew",
        Model(
            (
                Wire(1, 21, (-0.2, -0.15, 0), (0.2, 0.15, 0)),
                Wire(2, 17, (0.1, -0.2, 0.08), (-0.1, 0.15, 0.25), 0.0006),
            ),
            ((1, 11, 1.0),),
        ),
    )
    for n, perimeter in [(16, 0.1), (32, 1.0)]:
        r = perimeter / (2 * n * sin(pi / n))
        pts = [(r * cos(i * 2 * pi / n), r * sin(i * 2 * pi / n), 0.0) for i in range(n)]
        yield (
            f"loop_{n}",
            Model(
                tuple(
                    Wire(i + 1, 1, p, q, perimeter / 2000)
                    for i, (p, q) in enumerate(zip(pts, pts[1:] + pts[:1]))
                ),
                ((1, 1, 1.0),),
            ),
        )
    for angle in (5, 30, 60):
        yield f"fan_{angle}", symmetric_fan(angle)
    for scale in (0.25, 0.48, 0.75, 1.0, 1.5):
        yield f"length_{int(scale * 100)}", dipole(51, scale, 0.0005)
    for ground in (1, 2):
        for angle in (0, 45, 90):
            yield f"sloped_{angle}_g{ground}", sloped(angle, 0.5, ground)
    yield (
        "parallel_lines",
        Model(
            (
                Wire(1, 21, (-0.25, 0, 0), (0.25, 0, 0)),
                Wire(2, 21, (-0.25, 0, 0.01), (0.25, 0, 0.01)),
            ),
            ((1, 11, 1.0),),
        ),
    )
    yield (
        "folded",
        Model(
            (
                Wire(1, 21, (-0.24, 0, 0), (0.24, 0, 0)),
                Wire(2, 1, (0.24, 0, 0), (0.24, 0, 0.02)),
                Wire(3, 21, (0.24, 0, 0.02), (-0.24, 0, 0.02)),
                Wire(4, 1, (-0.24, 0, 0.02), (-0.24, 0, 0)),
            ),
            ((1, 11, 1.0),),
        ),
    )
    yield (
        "split",
        Model(
            (
                Wire(1, 10, (0, 0, -0.25), (0, 0, -0.25 / 21)),
                Wire(2, 1, (0, 0, -0.25 / 21), (0, 0, 0.25 / 21)),
                Wire(3, 10, (0, 0, 0.25 / 21), (0, 0, 0.25)),
            ),
            ((2, 1, 1.0),),
        ),
    )
    yield "reflector_small", reflector(7, 11, 0.2, -1)
    yield "reflector_free", reflector(25, 41, 0.2, -1)
    yield "reflector_soil", reflector(25, 41, 0.2, 2)


def symmetric_fan(angle, n=10):
    a = angle * pi / 180
    wires = [Wire(1, 1, (-0.01, 0, 0), (0.01, 0, 0), 0.0005)]
    for side in (-1, 1):
        for x, z, length in ((1, 0, 0.24), (cos(a), sin(a), 0.115)):
            wires.append(
                Wire(
                    len(wires) + 1,
                    n if length > 0.2 else n // 2,
                    (0.01 * side, 0, 0),
                    (side * (0.01 + length * x), 0, length * z),
                    0.0005,
                )
            )
    return Model(tuple(wires), ((1, 1, 1.0),))


def sloped(angle, height, ground, n=31):
    x = 0.25 * cos(angle * pi / 180)
    z = 0.25 * sin(angle * pi / 180)
    return Model(
        (Wire(1, n, (-x, 0, height - z), (x, 0, height + z)),), ((1, (n + 1) // 2, 1.0),), F, ground
    )


def reflector(count=25, n=41, spacing=0.2, ground=-1):
    """A 1 m wide curtain of isolated horizontal reflectors and a driven dipole.
    At ~300 MHz: 0.6 m passive rods, 0.48 m driver, 1 mm radius.
    """
    rods = tuple(Wire(1, n, (-0.3, 0, z), (0.3, 0, z)) for z in np.linspace(0.25, 1.25, count))
    driven = Wire(2, n, (-0.24, spacing, 0.75), (0.24, spacing, 0.75))
    return Model(rods + (driven,), ((2, (n + 1) // 2, 1.0),), F, ground)


def square_loop(radius, ek):
    a = 0.1324
    vertices = [(-a, 0, -a), (a, 0, -a), (a, 0, a), (-a, 0, a)]
    wires = tuple(
        Wire(i, 11, p, q, radius)
        for i, (p, q) in enumerate(zip(vertices, vertices[1:] + vertices[:1]), 1)
    )
    return Model(wires, ((1, 6, 1.0),), 300.0, ek=ek)


def published():
    # W4RNL, Appreciating EK. Segment length follows total length / 9.
    for ek in [False, True]:
        for i, r in enumerate([0.0001, 0.001, 0.01, 0.0134, 0.0179, 0.0269, 0.0537]):
            yield f"cebik_dipole_{i}_ek{int(ek)}", replace(dipole(9, 0.4836, r), f=300.0, ek=ek)
        for i, r in enumerate([0.0001, 0.001, 0.0048]):
            yield f"cebik_square_{i}_ek{int(ek)}", square_loop(r, ek)


def log_periodic_model():
    # Preserve the published rounding rather than regenerating ideal elements.
    half = [
        1,
        1.0753,
        1.1562,
        1.2432,
        1.3368,
        1.4374,
        1.5456,
        1.6619,
        1.787,
        1.9215,
        2.0662,
        2.2217,
    ]
    x = [
        0,
        -0.7527,
        -1.562,
        -2.4323,
        -3.368,
        -4.3742,
        -5.4562,
        -6.6195,
        -7.8705,
        -9.2156,
        -10.6619,
        -12.2171,
    ]
    radii = [
        0.00667,
        0.00717,
        0.00771,
        0.00829,
        0.00891,
        0.00958,
        0.01030,
        0.01108,
        0.01191,
        0.01281,
        0.01377,
        0.01481,
    ]
    counts = [5] * 5 + [7] * 5 + [9] * 2
    return Model(
        tuple(
            Wire(i, n, (a, -b, 0), (a, b, 0), r)
            for i, (a, b, r, n) in enumerate(zip(x, half, radii, counts, strict=True), 1)
        ),
        ((1, 3, 1.0),),
        f=46.29,
    )
