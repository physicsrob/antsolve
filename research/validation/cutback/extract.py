"""Recover just the 30 error bars of Fig. 3.13 from the Cambridge thesis PDF."""

from argparse import ArgumentParser
from bisect import bisect_left
from collections import defaultdict
import csv
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
import xml.etree.ElementTree as ET

DIGEST = "95ce702ee05dad16095ea68f6a8e89329ce2f7651d87db194e6f374781318763"
SEGMENT = re.compile(r"M\s+([\d.]+)\s+([\d.]+)\s+L\s+([\d.]+)\s+([\d.]+)\s*")


def paths(pdf):
    if sha256(pdf.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("check the PDF version and page before extracting")
    with TemporaryDirectory() as tmp:
        svg = Path(tmp) / "figure.svg"
        subprocess.run(
            ["pdftocairo", "-svg", "-f", "63", "-l", "63", pdf, svg], check=True
        )
        return list(ET.parse(svg).iter())


def read(pdf):
    # All coordinates are in the local frame of the plot, increasing upwards.
    # Group by transform. Identify each axis by two horizontal frame lines,
    # three ticks on the lower edge and two sets of 15 blue vertical bars.
    panels = defaultdict(lambda: ([], defaultdict(list)))
    curves = {}
    for path in paths(pdf):
        code = path.get("d", "")
        if (
            path.get("stroke", "").startswith("rgb(0%, 44.7")
            and code.count(" L ") > 1400
        ):
            curves[path.get("transform")] = [
                (float(x), float(y))
                for x, y in re.findall(r"(?:M|L) ([\d.]+) ([\d.]+)", code)
            ]
        if not (m := SEGMENT.fullmatch(path.get("d", ""))):
            continue
        x, y, xx, yy = map(float, m.groups())
        stroke = path.get("stroke", "")
        grey, blue = panels[path.get("transform")]
        if stroke.startswith("rgb(14.89"):
            grey.append((x, y, xx, yy))
        elif stroke.startswith("rgb(0%, 44.7") and x == xx and y != yy:
            blue[(x, y)].append(yy)

    output = []
    for frame, (grey, blue) in panels.items():
        # The legend has a single vertical stroke. Data have two half-bars.
        blue = {center: ends for center, ends in blue.items() if len(ends) == 2}
        if len(blue) != 15:
            continue
        bottom, top = sorted(row for row in grey if row[2] - row[0] > 3000)
        ticks = sorted(
            x
            for x, y, xx, yy in grey
            if y == bottom[1] and x == xx and 25 < yy - y < 40
        )
        t5, t10, t15 = ticks
        if abs(t10 - (t5 + t15) / 2) > 0.1:
            raise ValueError("frequency axis is not linear")
        name, low, span = ("bare", 0.99, 0.025) if bottom[0] > 700 else ("pvc", 1, 0.1)
        scale = span / (top[1] - bottom[1])
        for (x, y), ends in sorted(blue.items()):
            lower, upper = sorted(ends)
            if not (lower < y < upper and abs(y - (lower + upper) / 2) < 0.1):
                raise ValueError("broken or asymmetric bar")
            f = 5 + 10 * (x - t5) / (t15 - t5)
            n = low + (y - bottom[1]) * scale
            # Check the tabulated center against the full blue curve, including
            # the rounding in the tabulated frequency and index.
            line = curves[frame]
            key = t5 + (round(f, 4) - 5) * (t15 - t5) / 10
            i = bisect_left(line, (key, 0))
            (x1, y1), (x2, y2) = line[i - 1], line[i]
            curve = y1 + (y2 - y1) * (key - x1) / (x2 - x1)
            if abs(low + (curve - bottom[1]) * scale - round(n, 6)) > 5e-6:
                raise ValueError("bar center off measured curve")
            sd = (upper - lower) * scale / 2
            output.append([name, f"{f:.4f}", f"{n:.6f}", f"{sd:.6f}"])
    if [row[0] for row in output] != ["bare"] * 15 + ["pvc"] * 15:
        raise ValueError("check extraction against Poppler 24.02 and Fig. 3.13")
    if any(
        abs(float(a[1]) - float(b[1])) > 0.001 for a, b in zip(output[:15], output[15:])
    ):
        raise ValueError("the two panels cover different frequencies")
    return output


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("pdf", type=Path)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("wire", "GHz", "phase_index", "plotted_sd"))
    writer.writerows(read(cli.parse_args().pdf))
