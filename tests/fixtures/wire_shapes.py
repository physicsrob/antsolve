"""Curves and transformed wires used in independent geometry checks."""

from dataclasses import dataclass

from .cards import card


@dataclass(frozen=True)
class Case:
    name: str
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


def cases():
    arc = card("GA", (1, 12), 0.16, 0, 180, 0.001)
    taper = card("GW", (1, 7), 0, 0, -0.25, 0, 0, 0.25, 0)
    growth = card("GC", (0, 0), 1.1, 0.0005, 0.0015)
    yield Case("arc", (1, 6), (arc,))
    yield Case("arc_ground", (1, 6), (arc,), ground=True)
    yield Case("loop", (1, 1), (card("GA", (1, 24), 0.16, 0, 360, 0.001),))
    yield Case("taper", (1, 4), (taper, growth))
    yield Case("taper_ek", (1, 4), (taper, growth), ek=True)
    yield Case(
        "arc_taper", (2, 4), (arc, card("GW", (2, 7), -0.16, 0, 0, -0.16, 0.28, 0, 0), growth)
    )
    yield Case(
        "unused_fields",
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
        yield Case(name, (1, 10), (card("GH", (1, 20), 0.1, length, 0.04, ry, rx2, ry2, 0.001),))
    yield Case(
        "coils",
        (2, 10),
        (
            card("GH", (1, 20), 0.1, 0.2, 0.04, 0, 0.04, 0, 0.001),
            card("GM", (0, 0), 0, 90, 0, 0.2, 0, 0),
            card("GH", (2, 20), 0.1, -0.2, 0.04, 0.04, 0.06, 0.06, 0.001),
        ),
    )
