"""Read the dashed measured curves in Hertel Fig. 7.31 or its repeat in Fig. 7.32."""

from argparse import ArgumentParser
from bisect import bisect_left
import csv
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

DIGEST = "181a82436553b1960183cbefd26eb8d13fd443b99ac0df1630f5ce9815a8e38e"


def paths(pdf, page):
    if sha256(pdf.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("check the PDF version before extracting")
    with TemporaryDirectory() as tmp:
        svg = Path(tmp) / "figure.svg"
        subprocess.run(
            ["pdftocairo", "-svg", "-f", str(page), "-l", str(page), pdf, svg],
            check=True,
        )
        return list(ET.parse(svg).iter())


def curves(pdf, page):
    lower, span = (-1000, -1000, 0, 0), (2500, 2500, 2, 4)
    out = []
    # Frames and curves are in the same upright coordinate space. Keep only
    # the four dashed paths. The solid lines are simulation and axes.
    frame = None
    for item in paths(pdf, page):
        if item.get("stroke") is None:
            continue
        code = item.get("d", "")
        pairs = [
            (float(x), float(y))
            for x, y in re.findall(r"(?:M|L) ([\d.]+) ([\d.]+)", code)
        ]
        if len(pairs) == 5 and float(item.get("stroke-width")) < 0.12:
            (x0, y0), (x1, y1) = min(pairs), max(pairs)
            if not (175 < x1 - x0 < 181 and 123 < y1 - y0 < 127):
                raise ValueError("wrong frame or units")
            frame = x0, x1, y0, y1
        if not item.get("stroke-dasharray") or len(pairs) < 100:
            continue
        if frame is None or code.count("M") != 1 or "C" in code:
            raise ValueError("expected one polyline within each frame")
        x0, x1, y0, y1 = frame
        j = len(out)
        points = [
            (
                500 + (x - x0) * 3500 / (x1 - x0),
                lower[j] + (y - y0) * span[j] / (y1 - y0),
            )
            for x, y in pairs
        ]
        if any(p[0] >= q[0] for p, q in zip(points, points[1:])):
            raise ValueError("frequency must increase")
        out.append(points)
    if len(out) != 4 or out[0][0][1] < 0 or out[1][0][1] >= 0:
        raise ValueError("expected R, X, realized gain and gain in order")
    return out


def at(curve, mhz):
    if not curve[0][0] <= mhz <= curve[-1][0]:
        raise ValueError("outside measured trace")
    i = max(1, bisect_left(curve, (mhz,)))
    (x0, y0), (x1, y1) = curve[i - 1 : i + 1]
    return y0 + (y1 - y0) * (mhz - x0) / (x1 - x0)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("pdf", type=Path)
    cli.add_argument("--page", type=int, choices=[191, 193], default=191)
    args = cli.parse_args()
    traces = curves(args.pdf, args.page)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow("MHz R_ohm X_ohm Gr G".split())
    for freq in range(500, 3751, 50):
        writer.writerow([freq, *(f"{at(c, freq):.5f}" for c in traces)])
