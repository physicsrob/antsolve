"""Read magnitude and phase of Eyraud et al. Figs. 6–8 on a one-degree grid."""

from argparse import ArgumentParser
from cmath import rect
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from ..expanded.scattering import AXES, FINGERPRINT
from ..paired.native import emit, rows

# Poppler path coordinates of phase ticks at −130°, +130°, −3 rad and +3 rad.
TICKS = {
    6: (308.203125, 505.785156, 134.242188, 250.910156),
    7: (69.128906, 266.710938, 388.242188, 504.910156),
    8: (308.203125, 505.785156, 108.160156, 225.636719),
}
ANGLES = range(-130, 131)
FLOOR = -50


def amplitude(db):
    return 10 ** (db / 20)


def measurements():
    """The previous 10° readings on the displayed dBsm scale."""
    return {
        (int(r["figure"]), int(r["angle"])): float(r["measured_dBsm"].lstrip("<"))
        for r in rows(
            Path(__file__).resolve().parent.parent / "expanded" / "eyraud.csv"
        )
    }


def published():
    """Reconstruct phasors with a common scale. Leave clipped samples unknown."""
    data = {}
    for level in rows(Path(__file__).with_name("phases.csv")):
        for trace in ("measured", "CDM"):
            db, arg = level[trace + "_dBsm"], level[trace + "_rad"]
            if db.startswith("<") != (arg == ""):
                raise ValueError("off-scale sample needs a bound")
            key = trace, int(level["figure"]), int(level["angle"])
            data[key] = rect(amplitude(float(db)), float(arg)) if arg else None
    return data


def even_ratios(angles):
    """Measured perpendicular over vertical after adding opposite directions."""
    data = published()

    def pair(fig, a):
        return data["measured", fig, a] + data["measured", fig, -a]

    return {
        a: pair(8, a) / pair(7, a)
        for a in angles
        if a >= 0 and data["measured", 8, -a] is not None
    }


def samples(d, axes):
    left, right, bottom, top, lo, hi = axes
    values = {}
    for stroke in d.split("M ")[1:]:
        points = []
        for u, v in re.findall(r"([0-9.]+) ([0-9.]+)", stroke):
            a = 260 * (float(u) - left) / (right - left) - 130
            # Interior coordinates land at whole degrees. Preserve clipped endpoints.
            if abs(a - round(a)) < 0.12:
                a = round(a)
            points.append((a, lo + (hi - lo) * (float(v) - bottom) / (top - bottom)))
        for (a, x), (b, y) in pairwise(points):
            if not 0 < b - a <= 15:
                raise ValueError("verify graph scale")
            for angle in range(int(a), int(b) + 1):
                if a <= angle <= b:
                    if lo == -3 and abs(y - x) > 3 and a < angle < b:
                        raise ValueError("phase wrap across interpolated point")
                    values[angle] = round(x + (y - x) * (angle - a) / (b - a), 4)
    return values


def curves(svg, figures):
    for path in ElementTree.parse(svg).iter("{http://www.w3.org/2000/svg}path"):
        d = path.get("d", "")
        if len(d) < 3500 or not path.get("stroke"):
            continue
        x, y = map(float, d.split()[1:3])
        for fig in figures:
            for scale, axes in (("rad", (*TICKS[fig], -3, 3)), ("dBsm", AXES[fig])):
                left, _, bottom, top, *_ = axes
                if abs(x - left) < 0.01 and bottom < y < top:
                    name = "CDM" if path.get("stroke-dasharray") else "measured"
                    yield (fig, name, scale), samples(d, axes)


def extract(pdf):
    if sha256(pdf.read_bytes()).hexdigest() != FINGERPRINT:
        raise ValueError("use the authors' copy of RS4018")
    paths = {}
    with TemporaryDirectory() as temp:
        svg = Path(temp) / "page.svg"
        for page, figs in (("6", (6,)), ("7", (7, 8))):
            subprocess.run(
                [
                    "pdftocairo",
                    "-svg",
                    "-f",
                    page,
                    "-l",
                    page,
                    str(pdf.resolve()),
                    str(svg),
                ],
                check=True,
            )
            for key, points in curves(svg, figs):
                if key in paths:
                    raise ValueError("ambiguous published path")
                paths[key] = points
    for f in TICKS:
        for a in ANGLES:
            row = dict(figure=f, angle=a)
            for name in ("measured", "CDM"):
                level = paths[f, name, "dBsm"].get(a)
                if level is None and (f != 8 or not -12 <= a <= 3):
                    raise ValueError("unexpected break in curve")
                row[name + "_dBsm"] = "<-50" if level is None else level
                row[name + "_rad"] = "" if level is None else paths[f, name, "rad"][a]
            yield row


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("pdf", type=Path)
    emit(extract(cli.parse_args().pdf))
