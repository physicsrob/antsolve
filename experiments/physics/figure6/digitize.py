"""Recover the centers of selected plotted circles. No PDF or raster is stored."""

from argparse import ArgumentParser
import csv
from dataclasses import dataclass
from hashlib import sha256
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from PIL import Image
from scipy import ndimage

SHA256 = "24c09abea743bae260f3b44d8888685339030fb3628a777605a8c0cf1f2545c1"
INDICES = (14, 19, 25, 26, 27, 40)


@dataclass(frozen=True)
class Panel:
    left: float
    right: float
    top: float
    bottom: float
    max_ohm: float

    def mhz(self, x):
        return 100 + 500 * (x - self.left) / (self.right - self.left)

    def ohm(self, y):
        return self.max_ohm - 3000 * (y - self.top) / (self.bottom - self.top)


# Zero-based pixel centers in the embedded RGB bitmap.
R = Panel(146, 991.5, 47, 736.5, 3000)
X = Panel(150.5, 997.5, 931.5, 1619, 1500)
# Separately read envelopes on the dashed free-space trace. Include line
# thickness and +/- 1.5 px horizontally, widening at corners. None for an
# obscured trace. These are graphical estimates, not confidence intervals.
AIR_ROWS = {
    14: (None, (1267, 1274)),
    19: ((675, 682), (1161, 1171)),
    25: ((288, 336), (1056, 1078)),
    26: ((176, 204), (1166, 1210)),
    27: ((165, 185), (1366, 1416)),
    40: ((716, 721), (1332, 1344)),
}


def raster(pdf):
    if sha256(pdf.read_bytes()).hexdigest() != SHA256:
        raise ValueError("only calibrated for the original author-hosted PDF")
    with tempfile.TemporaryDirectory() as d:
        subprocess.run(
            ["pdfimages", "-f", "6", "-l", "6", "-png", pdf, Path(d) / "fig"], check=True
        )
        for p in Path(d).glob("fig-*.png"):
            with Image.open(p) as img:
                if img.size == (1024, 1776):
                    return np.asarray(img.convert("L"))
    raise ValueError("could not locate the 1024 x 1776 bitmap")


def centers(data, panel, threshold):
    """Find black circles from cores too thick for lines, text and grid."""
    distance = ndimage.distance_transform_edt(data < threshold)
    core = distance > 3.5
    labels, count = ndimage.label(core)
    points = ndimage.center_of_mass((distance * core) ** 2, labels, np.arange(1, count + 1))
    results = {}
    for y, x in points:
        if not (panel.top < y < panel.bottom and panel.left < x < panel.right):
            continue
        if (panel == R and ((x > 414 and y < 144) or (520 < x < 800 and 180 < y < 450))) or (
            panel == X and ((x > 424 and y < 1112) or (590 < x < 865 and 1370 < y < 1600))
        ):
            continue
        if distance[round(y), round(x)] < 5.1:
            continue
        f = panel.mhz(x)
        n = round((f - 10) * 60 / 590)
        if not (10 <= n <= 59 and abs(10 + n * 590 / 60 - f) <= 1.3):
            continue
        if n in results:
            raise ValueError(f"ambiguous marker for {n}: {results[n]}, {(x, y)}")
        results[n] = (x, y)
    return results


def readout(data):
    rows = []
    for label, panel in (("R", R), ("X", X)):
        runs = [centers(data, panel, t) for t in (35, 95, 155)]
        indices = sorted(runs[1])
        step = np.polyfit(indices, [panel.mhz(runs[1][n][0]) for n in indices], 1)
        if len(indices) < 47 or abs(step[1] - 10) > 0.6 or abs(step[0] - 590 / 60) > 0.02:
            raise AssertionError("marker spacing or offset no longer reproduces")
        residuals = [abs(panel.mhz(runs[1][n][0]) - (10 + n * 590 / 60)) for n in indices]
        print(
            label,
            len(indices),
            "markers, MHz step and offset",
            step,
            "max residual (MHz)",
            max(residuals),
        )
        for n in INDICES:
            xy = np.asarray([run[n] for run in runs])
            center = xy[1]
            x, y = center
            bounds = AIR_ROWS[n][int(label == "X")]
            delta = abs(xy - center).max()
            if delta >= 1:
                raise ValueError("threshold sensitivity exceeds one pixel")
            rows.append(
                dict(
                    n=n,
                    part=label,
                    mhz=round(10 + n * 590 / 60, 6),
                    x_px=round(x, 2),
                    y_px=round(y, 2),
                    threshold_shift_px=round(delta, 2),
                    plotted_mhz=round(panel.mhz(x), 2),
                    loaded_ohm=round(panel.ohm(y)),
                    bare_min_ohm=int(np.floor(panel.ohm(bounds[1]))) if bounds else "",
                    bare_max_ohm=int(np.ceil(panel.ohm(bounds[0]))) if bounds else "",
                )
            )
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    rows = readout(raster(args.pdf))
    path = Path(__file__).with_name("plot.csv")
    if args.write:
        with path.open("w", newline="") as f:
            wr = csv.DictWriter(f, rows[0].keys(), lineterminator="\n")
            wr.writeheader()
            wr.writerows(rows)
    else:
        with path.open(newline="") as f:
            saved = list(csv.DictReader(f))
        if saved != [{k: str(v) for k, v in r.items()} for r in rows]:
            raise AssertionError("digitization changed")
