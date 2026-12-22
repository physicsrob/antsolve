"""Read the printed RCS curves in the authors' PDF, including out-of-frame nulls."""

from argparse import ArgumentParser
from hashlib import sha256
from itertools import pairwise
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from ..paired.native import emit
from .polyethylene import ANGLES

FINGERPRINT = "030afc64b24c19298e847b2b1ed4838c9e98b1646b753d9b73c69f253cd0e257"
# Poppler SVG coordinates. Nominal -130 and 130 degrees, low and high
# labeled y ticks, respective dBsm. Figure 6 does not start at a tick.
AXES = {
    6: (308.257812, 506.054688, 297.328125, 408.175781, -45, -10),
    7: (69.183594, 266.980469, 540.023438, 661.839844, -50, -15),
    8: (308.257812, 506.054688, 260.371094, 382.519531, -50, -15),
}


def sample(path, fig):
    left, right, bottom, top, lo, hi = AXES[fig]
    traces = []
    for subpath in path.split("M ")[1:]:
        coords = re.findall(r"([0-9.]+) ([0-9.]+)", subpath)
        points = []
        for x, y in coords:
            a = 260 * (float(x) - left) / (right - left) - 130
            # Corners are intended at whole degrees. Allow the printed
            # coordinate quantization, retaining off-grid clipping points.
            if abs(a - round(a)) < 0.12:
                a = round(a)
            r = lo + (hi - lo) * (float(y) - bottom) / (top - bottom)
            points.append((a, r))
        if not all(0 < b - a <= 12 for (a, _), (b, _) in pairwise(points)):
            raise ValueError("check the frequency and angle axes")
        traces.append(points)
    out = {}
    for target in ANGLES:
        for trace in traces:
            for (a, y), (b, z) in pairwise(trace):
                if a <= target <= b:
                    out[target] = round(y + (z - y) * (target - a) / (b - a), 2)
        if target not in out:
            if (
                fig != 8
                or len(traces) != 2
                or not traces[0][-1][0] < target < traces[1][0][0]
            ):
                raise ValueError("unexplained gap in figure")
            out[target] = "<-50"
    return out


def paths(svg, figures):
    # The magnitude panels have longer dashes than the phase panels.
    # Select by the bounding box to keep the solid and dashed paths separate.
    data = {}
    for path in ElementTree.parse(svg).iter("{http://www.w3.org/2000/svg}path"):
        d = path.get("d", "")
        if len(d) < 3500 or not path.get("stroke"):
            continue
        x, y = map(float, d.split()[1:3])
        for fig in figures:
            left, _, bottom, top, _, _ = AXES[fig]
            if abs(x - left) > 0.01 or not bottom < y < top:
                continue
            key = fig, "cdm" if path.get("stroke-dasharray") else "measured"
            if key in data:
                raise ValueError("ambiguous published trace")
            data[key] = sample(d, fig)
    for fig in figures:
        for angle in ANGLES:
            yield dict(
                figure=fig,
                angle=angle,
                measured_dBsm=data[fig, "measured"][angle],
                CDM_dBsm=data[fig, "cdm"][angle],
            )


def extract(pdf):
    if sha256(pdf.read_bytes()).hexdigest() != FINGERPRINT:
        raise ValueError("calibrated for the authors' copy of RS4018")
    with TemporaryDirectory() as temp:
        svg = Path(temp) / "page.svg"
        for page, figures in (("6", (6,)), ("7", (7, 8))):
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
            yield from paths(svg, figures)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    emit(extract(parser.parse_args().pdf))
