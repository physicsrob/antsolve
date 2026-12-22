"""Sample the two polar sweeps, the 20-order calculation and the dB map."""

from argparse import ArgumentParser
from cmath import rect
from hashlib import sha256
from itertools import pairwise
from math import radians
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from ..paired.native import emit
from .sphere import ANGLES

DIGEST = "3dff66c0bf26f3a9b6af67a411a30f6feaef3a706b5e0c370553f2f2359a52a6"


def points(path, steps):
    """Transform SVG path samples to the page, with y increasing upward."""
    a, b, c, d, e, f = map(float, path.get("transform")[7:-1].split(","))
    if b or c or abs(a + d) > 1e-7:
        raise ValueError("unexpected axes")
    tokens = iter(path.get("d").split())

    def coord():
        return complex(e + a * float(next(tokens)), -f - d * float(next(tokens)))

    if next(tokens) != "M":
        raise ValueError("no start point")
    z = coord()
    yield z
    for command in tokens:
        if command == "L":
            z = coord()
            yield z
        elif command == "C":
            u, v, w = coord(), coord(), coord()
            for j in range(1, steps + 1):
                t = j / steps
                s = 1 - t
                yield s**3 * z + 3 * s * s * t * u + 3 * s * t * t * v + t**3 * w
            z = w
        else:
            raise ValueError(command)


def crossings(curve, angle):
    """All intersections of the trace with a ray, each vertex counted once."""
    rot = rect(1, -radians(angle))
    result = []
    for a, b in pairwise(p * rot for p in curve):
        if min(a.imag, b.imag) <= 0 < max(a.imag, b.imag):
            r = a.real + (b.real - a.real) * a.imag / (a.imag - b.imag)
            if r > 0:
                result.append(r)
    return result


def readings(svg, steps=128):
    paths = [p for p in ElementTree.parse(svg).iter() if p.get("stroke")]
    for f, n in ((9740, 2), (8700, 9)):
        # The outer ring is four cubic arcs beginning on the right.
        rim = list(points(paths[n], steps))[::steps]
        origin = sum(rim[:4]) / 4
        radius = abs(rim[0] - rim[2]) / 2
        if len(rim) != 5 or not 59 < radius < 61:
            raise ValueError("axis calibration")
        curves = []
        for path, color in zip(
            paths[n + 2 : n + 5], ("92.", "23.", "23."), strict=True
        ):
            if not path.get("stroke").startswith("rgb(" + color):
                raise ValueError("unexpected stroke")
            curves.append([(p - origin) / radius for p in points(path, steps)])
        for a in ANGLES:
            yield f, a, *(crossings(c, a) for c in curves)


def outer(intersections):
    """Keep the outward branch. Printing curves near the center can double back."""
    if not intersections or sum(x > 0.01 for x in intersections) > 1:
        raise ValueError(intersections)
    return round(max(intersections), 5)


def extract(pdf):
    if sha256(pdf.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("use the published Rolly et al. PDF with vector traces")
    with TemporaryDirectory() as temp:
        svg = Path(temp) / "polar.svg"
        subprocess.run(
            ["pdftocairo", "-f", "4", "-l", "4", "-svg", str(pdf), str(svg)],
            check=True,
        )
        for f, angle, theory, trace_a, trace_b in readings(svg):
            yield dict(
                MHz=f,
                angle=angle,
                theory=outer(theory),
                blue_a=outer(trace_a) if trace_a else "",
                blue_b=outer(trace_b) if trace_b else "",
                folded=int(max(map(len, (theory, trace_a, trace_b))) > 1),
            )


PREPRINT = "a75cba6fb079c6585cb075f85a36ad7c0e902b3cb608c87db1d554dd22e9b417"


def heatmap(pdf):
    """Extract published colors of Fig. 2 without JPEG losses. Pixels count from zero."""
    if sha256(pdf.read_bytes()).hexdigest() != PREPRINT:
        raise ValueError("use the authors' preprint with the lossless image in Fig. 2")
    with TemporaryDirectory() as temp:
        prefix = Path(temp) / "panel"
        subprocess.run(
            ["pdfimages", "-f", "5", "-l", "5", str(pdf), str(prefix)],
            check=True,
        )
        data = (prefix.parent / "panel-000.ppm").read_bytes()
    magic, size, maxval, rgb = data.split(b"\n", 3)
    if (magic, size, maxval, len(rgb)) != (b"P6", b"1064 710", b"255", 3 * 1064 * 710):
        raise ValueError("Fig. 2 pixel calibration")

    def color(x, y):
        i = 3 * (1064 * y + x)
        return rgb[i : i + 3]

    palette = list(dict.fromkeys(color(981, y) for y in range(64, 615)))
    if len(palette) != 64:
        raise ValueError("expected 64 shades on the 0 to -15 dB scale")

    def bin_at(x, y):
        v = color(x, y)
        return palette.index(v)

    for f in (8700, 9740):
        for gap, left in ((5, 139), (10, 438), (20, 737)):
            for angle in range(0, 181, 10):
                x = left + round(225 * angle / 180)
                m = 63 + round(221 * (10000 - f) / 2000)
                yield dict(
                    MHz=f,
                    gap_mm=gap,
                    angle=angle,
                    measurement_bin=bin_at(x, m),
                    theory_bin=bin_at(x, m + 336),
                )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--published", type=Path)
    source.add_argument("--preprint", type=Path)
    args = parser.parse_args()
    emit(extract(args.published) if args.published else heatmap(args.preprint))
