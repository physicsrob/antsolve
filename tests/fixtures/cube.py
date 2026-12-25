"""Pair of dipoles beside a cube in free space or above soil."""

from .cards import card
from .patch_join import CORNERS


def deck(name):
    """Two seven-segment vertical dipoles around a closed cube at wavelength 2 m."""
    if name not in ("free", "soil"):
        raise ValueError("unknown mixed geometry")
    lines = [
        f"CE Mixed cube {name}",
        card("GW", (1, 7), -0.42, -0.07, 0.3, -0.42, -0.07, 1.24, 0.002),
        card("GW", (2, 7), 0.46, 0.11, 0.4, 0.46, 0.11, 1.34, 0.002),
    ]
    for face in CORNERS:
        a, b, c = [(x / 10, y / 10, 0.8 + z / 10) for x, y, z in face]
        lines.extend([card("SP", (0, 1), *a, *b), card("SC", (0, 1), *c)])
    lines.append(card("GE", (int(name == "soil"), 0)))
    if name == "soil":
        lines.append(card("GN", (0, 0, 0, 0), 13.0, 0.005))
    lines.append(card("FR", (0, 1, 0, 0), 149.9))
    lines.append(card("EX", (0, 1, 4, 0), 1.0))
    lines.extend([card("RP", (0, 4, 2, 0), 15.0, 20.0, 20.0, 90.0), "EN"])
    return ("\n".join(lines) + "\n").encode("ascii")
