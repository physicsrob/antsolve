"""Curves and transformed wires used in independent geometry checks."""

from dataclasses import dataclass

from .cards import card


@dataclass(frozen=True)
class Case:
    name: str
    segments: int
    feed: tuple[int, int]
    geometry: tuple[str, ...]
    ground: bool = False
    ek: bool = False

    def deck(self):
        lines = [f"CE Wire control {self.name}", *self.geometry, card("GE", (int(self.ground), 0))]
        if self.ground:
            lines.append("GN  1")
        if self.ek:
            lines.append("EK")
        lines += [
            card("EX", (0, *self.feed, 0), 1),
            card("RP", (0, 4, 2, 1000), 15, 20, 20, 90),
            "EN",
        ]
        return ("\n".join(lines) + "\n").encode("ascii")

    @property
    def free_only(self):
        return any(c.startswith("GH") for c in self.geometry)


def cases():
    arc = card("GA", (1, 12), 0.16, 0, 180, 0.001)
    short = card("GA", (1, 9), 0.22, -35, 35, 0.001)
    taper = card("GW", (1, 7), 0, 0, -0.25, 0, 0, 0.25, 0)
    growth = card("GC", (0, 0), 1.1, 0.0005, 0.0015)
    yield Case("arc", 12, (1, 6), (arc,))
    yield Case("arc_ground", 12, (1, 6), (arc,), ground=True)
    yield Case("arc_reverse", 12, (1, 6), (card("GA", (1, 12), 0.16, 150, -45, 0.001),))
    yield Case("loop", 24, (1, 1), (card("GA", (1, 24), 0.16, 0, 360, 0.001),))
    yield Case("loop_reverse", 24, (1, 12), (card("GA", (1, 24), 0.16, 275, -85, 0.001),))
    yield Case("closed_arch", 21, (2, 5), (arc, card("GW", (2, 9), -0.16, 0, 0, 0.16, 0, 0, 0.001)))
    yield Case("arc_reflect", 18, (11, 5), (short, card("GX", (10, 100))))
    yield Case("arc_rotate", 27, (21, 5), (short, card("GR", (10, 3))))
    yield Case(
        "arc_move",
        18,
        (11, 5),
        (short, card("GM", (10, 1), 15, 0, 0, 0, 0.35, 0), card("GS", (0, 0), 0.8)),
    )
    yield Case("taper", 7, (1, 4), (taper, growth))
    yield Case("taper_ek", 7, (1, 4), (taper, growth), ek=True)
    yield Case("taper_radii", 7, (1, 4), (taper, card("GC", (0, 0), 1, 0.002, 0.0005)))
    yield Case("taper_lengths", 7, (1, 4), (taper, card("GC", (0, 0), 0.9, 0.001, 0.001)))
    yield Case(
        "taper_oblique",
        9,
        (1, 5),
        (
            card("GW", (1, 9), -0.12, 0.19, 0.4, 0.1, -0.1, 0.1, 0),
            card("GC", (0, 0), 0.91, 0.0017, 0.0007),
        ),
        ground=True,
    )
    yield Case("taper_copy", 14, (11, 4), (taper, growth, card("GM", (10, 1), 0, 0, 0, 0.3, 0, 0)))
    yield Case(
        "arc_taper", 19, (2, 4), (arc, card("GW", (2, 7), -0.16, 0, 0, -0.16, 0.28, 0, 0), growth)
    )
    yield Case(
        "unused_fields",
        19,
        (2, 4),
        (
            card("GA", (1, 12), 0.16, 0, 180, 0.001, 1.9, 2, 3),
            card("GW", (2, 7), -0.16, 0, 0, -0.16, 0.28, 0, 0),
            card("GC", (2, 7), 1.1, 0.0005, 0.0015, 4, 3, 2, 1),
        ),
    )
    for name, length, ry, rx2, ry2 in (
        ("helix", 0.2, 0.04, 0.04, 0.04),
        ("helix_reversed", -0.2, 0.04, 0.04, 0.04),
        ("helix_default", 0.2, 0, 0.04, 0),
        ("helix_ellipse", 0.2, 0.03, 0.04, 0.02),
        ("helix_ellipse_y", 0.2, 0.06, 0.04, 0.06),
        ("helix_cone", 0.2, 0.04, 0.06, 0),
        ("helix_cone_reversed", -0.2, 0.035, 0.02, 0.025),
        ("helix_cone_zero", 0.2, 0, 0.06, 0),
    ):
        yield Case(
            name, 20, (1, 10), (card("GH", (1, 20), 0.1, length, 0.04, ry, rx2, ry2, 0.001),)
        )
    yield Case(
        "coils",
        40,
        (2, 10),
        (
            card("GH", (1, 20), 0.1, 0.2, 0.04, 0, 0.04, 0, 0.001),
            card("GM", (0, 0), 0, 90, 0, 0.2, 0, 0),
            card("GH", (2, 20), 0.1, -0.2, 0.04, 0.04, 0.06, 0.06, 0.001),
        ),
    )
