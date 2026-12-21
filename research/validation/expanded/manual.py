"""Sample NEC-5 in Figs. 3.1.3 and 3.1.4 at the published measurement frequencies."""

from argparse import ArgumentParser
from bisect import bisect_left
from hashlib import sha256
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from xml.etree import ElementTree

from compatibility.validation.box_points import AXES, FREQUENCIES_MHZ, PDF_SHA256
from ..paired.native import emit


def sample(points, axes):
    left, right, low, high, g0, g1 = axes
    X = [1000 + 1000 * (x - left) / (right - left) for x, y in points]
    Y = [g0 + (g1 - g0) * (y - low) / (high - low) for x, y in points]
    if sorted(set(X)) != X or abs(X[0] - 1000) > 1 or abs(X[-1] - 2000) > 1:
        raise ValueError("unexpected NEC-5 frequency axis")
    result = {}
    for f in FREQUENCIES_MHZ:
        i = bisect_left(X, f)
        # Use the stroke at the nominal frequency. The knots are irregular.
        dx = X[i] - X[i - 1]
        if dx > 21:
            raise ValueError("gap in published curve")
        at = Y[i - 1] + (f - X[i - 1]) * (Y[i] - Y[i - 1]) / dx
        result[f] = round(at, 1)
    return result


def extract(pdf):
    if sha256(pdf.read_bytes()).hexdigest() != PDF_SHA256:
        raise ValueError("expected the same manual as the measurement extraction")
    with TemporaryDirectory() as temp:
        svg = Path(temp) / "page.svg"
        subprocess.run(
            [
                "pdftocairo",
                "-f",
                "35",
                "-l",
                "35",
                "-svg",
                str(pdf.resolve()),
                str(svg),
            ],
            check=True,
        )
        page = ElementTree.parse(svg)
    # Green = model 1, blue = model 2. Red is the measured series,
    # independently digitized by compatibility.validation.box_points.
    for model, prefix in ((1, "rgb(40.04"), (2, "rgb(26.85")):
        paths = []
        for path in page.iter("{http://www.w3.org/2000/svg}path"):
            if path.get("stroke", "").startswith(prefix) and path.get(
                "transform", ""
            ).endswith(("207.072)", "392.868)")):
                points = re.findall(r"[ML] ([0-9.]+) ([0-9.]+)", path.get("d", ""))
                if len(points) > 10:
                    paths.append([(float(x), float(y)) for x, y in points])
        curves = [sample(p, a) for p, a in zip(paths, AXES, strict=True)]
        for pos, i in (("center", 0), ("corner", 2)):
            for f in FREQUENCIES_MHZ:
                yield dict(
                    model=model,
                    position=pos,
                    frequency_mhz=f,
                    G_mS=curves[i][f],
                    B_mS=curves[i + 1][f],
                )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("manual", type=Path)
    emit(extract(p.parse_args().manual))
