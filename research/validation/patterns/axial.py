"""Compare the two axial directions in Rolly et al. Figs. 1(c) and 2."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from ..expanded.polar import PREPRINT
from ..paired.native import emit
from .sphere import FREQUENCIES


def panel(pdf, page, width, height, scale_x, scale_y):
    with TemporaryDirectory() as name:
        dest = Path(name) / "image"
        subprocess.run(
            ["pdfimages", "-f", str(page), "-l", str(page), pdf, dest], check=True
        )
        raw = (dest.parent / "image-000.ppm").read_bytes()
    magic, wh, depth, pixels = raw.split(b"\n", 3)
    if (magic, wh, depth, len(pixels)) != (
        b"P6",
        f"{width} {height}".encode(),
        b"255",
        3 * width * height,
    ):
        raise ValueError("unexpected panel dimensions")

    def colour(x, y):
        start = 3 * (x + width * y)
        return pixels[start : start + 3]

    palette = list(dict.fromkeys(colour(scale_x, y) for y in scale_y))
    if len(palette) != 64:
        raise ValueError(f"expected 64 bins, page {page} has {len(palette)}")

    return lambda x, y: palette.index(colour(x, y))


def extract(pdf):
    if sha256(pdf.read_bytes()).hexdigest() != PREPRINT:
        raise ValueError("use the preprint with lossless colour maps")
    bare = panel(pdf, 3, 785, 528, 707, range(13, 483))
    loaded = panel(pdf, 5, 1064, 710, 981, range(64, 615))
    for f in FREQUENCIES:
        t = (10000 - f) / 2000
        for gap, left in ((0, 64), (5, 139), (10, 438), (20, 737)):
            read = loaded if gap else bare
            right = left + 225 if gap else 670
            y = 63 + round(221 * t) if gap else 11 + round(469 * t)
            for dx in (0, 1):
                for dy in (-1, 0, 1):
                    yield dict(
                        MHz=f,
                        case=gap or "bare",
                        inward=dx,
                        offset=dy,
                        front_bin=read(left + dx, y + dy),
                        rear_bin=read(right - dx, y + dy),
                    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    emit(extract(p.parse_args().pdf))
