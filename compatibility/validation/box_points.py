"""Recover a few approximate *secondary* measurement anchors from the supplied PDF.

Uses the red polylines in the upper four panels of PDF p.35 (printed p.33),
not the computed green or blue curves. Does not save page images or original
curves. Calibrations below apply to the exact PDF and Poppler layout only.
"""

import argparse
import csv
import hashlib
from pathlib import Path
import re
import subprocess
import sys
import tempfile
from xml.etree import ElementTree

PDF_SHA256 = "5b4b63925fbc17c1d4314e9f5775a6b42cc0a5452f378b114e6887ad676710a0"
# Untransformed coordinates after pdftocairo 24.02.0 SVG conversion.
# x at 1 and 2 GHz, y of two labeled ticks, their values in millisiemens.
# Conductance and susceptance have independently calibrated axes.
AXES = (
    (267.495, 2326.891, 258.941, 1319.567, 0, 40),  # Fig. 3.1.3 G
    (2866.268, 4823.129, 715.194, 1493.951, 0, 30),  # Fig. 3.1.3 B
    (313.124, 2330.623, 440.628, 1475.644, 5, 20),  # Fig. 3.1.4 G
    (2894.373, 4895.020, 341.854, 1303.126, -5, 10),  # Fig. 3.1.4 B
)
FREQUENCIES_MHZ = (1060, 1120, 1140, 1160, 1180, 1200, 1280, 1340)


def read_traces(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA256:
        raise ValueError("Unexpected PDF. Recalibrate on this edition before use.")
    with tempfile.TemporaryDirectory() as tmp:
        svg = Path(tmp) / "page.svg"
        subprocess.run(
            ["pdftocairo", "-f", "35", "-l", "35", "-svg", str(pdf.resolve()), str(svg)],
            check=True,
        )
        page = ElementTree.parse(svg)
    curves = []
    for p in page.iter("{http://www.w3.org/2000/svg}path"):
        red = p.get("stroke", "").startswith("rgb(92.99")
        upper = p.get("transform", "").endswith(("207.072)", "392.868)"))
        if not (red and upper):
            continue
        points = re.findall(r"[ML] ([0-9.]+) ([0-9.]+)", p.get("d", ""))
        if len(points) > 10:  # ignore legends
            curves.append([(float(x), float(y)) for x, y in points])
    if len(curves) != 4:
        raise ValueError("Expected four red measurement traces. Check Poppler version.")
    return curves


def sample(points, axes):
    left, right, low, high, g0, g1 = axes
    result = {}
    for x, y in points:
        mhz = 1000 + 1000 * (x - left) / (right - left)
        nearest = round(mhz)
        if nearest in FREQUENCIES_MHZ:
            if nearest in result or abs(nearest - mhz) > 0.5:
                raise ValueError("Ambiguous point on frequency axis")
            result[nearest] = round(g0 + (g1 - g0) * (y - low) / (high - low), 1)
    if set(result) != set(FREQUENCIES_MHZ):
        raise ValueError("Expected one source vertex at each nominal frequency")
    return result


def extract(pdf):
    curves = [sample(p, a) for p, a in zip(read_traces(pdf), AXES, strict=True)]
    for position, i in (("center", 0), ("corner", 2)):
        for f in FREQUENCIES_MHZ:
            yield position, f, curves[i][f], curves[i + 1][f]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    rows = list(extract(parser.parse_args().pdf))
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("position", "frequency_mhz", "G_mS_approx", "B_mS_approx"))
    writer.writerows(rows)
