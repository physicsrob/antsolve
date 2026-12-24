"""Pair of dipoles beside a cube, with optional networks, ground and field requests."""

from .cards import card
from .patch_join import CORNERS

CASES = (
    "free",
    "nt",
    "tl",
    "near",
    "perfect",
    "soil",
    "sommerfeld",
    "perfect_near",
    "soil_near",
    "sommerfeld_near",
)


def deck(name):
    """Two seven-segment vertical dipoles around a closed cube at wavelength 2 m."""
    if name not in CASES:
        raise ValueError("unknown mixed geometry")
    ground = {"perfect": 1, "soil": 0, "sommerfeld": 2}.get(name.removesuffix("_near"))
    lines = [
        f"CE Mixed cube {name}",
        card("GW", (1, 7), -0.42, -0.07, 0.3, -0.42, -0.07, 1.24, 0.002),
        card("GW", (2, 7), 0.46, 0.11, 0.4, 0.46, 0.11, 1.34, 0.002),
    ]
    for face in CORNERS:
        a, b, c = [(x / 10, y / 10, 0.8 + z / 10) for x, y, z in face]
        lines.extend([card("SP", (0, 1), *a, *b), card("SC", (0, 1), *c)])
    lines.append(card("GE", (int(ground is not None), 0)))
    if ground is not None:
        soil = () if ground == 1 else (13.0, 0.005)
        lines.append(card("GN", (ground, 0, 0, 0), *soil))
    lines.append(card("FR", (0, 1, 0, 0), 149.9))
    if name == "nt":
        lines.append(card("NT", (1, 4, 2, 4), 0.012, 0.006, -0.01, -0.005, 0.016, 0.003))
    if name == "tl":
        lines.append(card("TL", (1, 4, 2, 4), 50.0, 0.43))
    lines.append(card("EX", (0, 1, 4, 0), 1.0))
    if name.endswith("near"):
        for code in ("NE", "NH"):
            lines.append(card(code, (0, 2, 2, 1), -0.14, -0.25, 1.08, 0.27, 0.53, 0.0))
    lines.extend([card("RP", (0, 4, 2, 0), 15.0, 20.0, 20.0, 90.0), "EN"])
    return ("\n".join(lines) + "\n").encode("ascii")
