"""Check column occupancy against the 1981 Part III scan with Poppler. No OCR."""

import argparse
from pathlib import Path
import subprocess

from .cards import COMMENTS, PRINTED, printed
from compatibility.fortran.build import digest

PART_III = "4510d7981a13f73181e6ad47efb576f87288e0d9467cbb5e09f33e1fe9252bcb"

# Per-page calibration at 200 dpi. Origin is the first character centre.
# Successive columns add (dx, sy) pixels. Successive rows add (sx, dy).
GRID = {
    97: (299, 306.5, 11.444, 22.23, -0.125, 0.078),
    116: (224, 355.2, 11.49, 22.10, -0.115, 0.077),
    124: (245, 339, 11.48, 22.19, -0.090, 0.096),
    134: (233.6, 351, 11.52, 22.22, -0.014, 0.046),
    144: (226, 338, 11.52, 22.20, 0.15, -0.044),
    157: (277.2, 336, 11.43, 22.33, -0.035, -0.01),
}


def raster(path, page):
    number = str(page + 8)
    pgm = subprocess.check_output(
        ["pdftoppm", "-gray", "-singlefile", "-r", "200", "-f", number, "-l", number, path],
        timeout=30,
    )
    magic, size, maximum, pixels = pgm.split(b"\n", 3)
    width, height = map(int, size.split())
    if magic != b"P5" or maximum != b"255" or len(pixels) != width * height:
        raise ValueError("unexpected PGM raster")
    return pixels, width


def occupancy(pixels, width, page, deck):
    x0, y0, dx, dy, sx, sy = GRID[page]
    marks = 0
    rows = 0
    discrepancies = []
    for i, line in enumerate(deck.splitlines()):
        if line.startswith(COMMENTS):
            continue
        rows += 1
        for j, c in enumerate(line.decode("ascii").ljust(80)):
            x = round(x0 + i * sx + j * dx)
            y = round(y0 + i * dy + j * sy)
            ink = sum(
                v < 180
                for k in range(y - 8, y + 9)
                for v in pixels[k * width + x - 4 : k * width + x + 5]
            )
            marks += c != " "
            # Allow noise and a little bleed into adjacent blank cells.
            if (c != " " and ink == 0) or (c == " " and ink > 15):
                discrepancies.append((i + 1, j + 1, c, ink))
    return rows, marks, discrepancies


def verify(path):
    if digest(path) != PART_III:
        raise ValueError("expected the 187-page January 1981 Part III PDF")
    for name, (page, _) in PRINTED.items():
        rows, marks, differences = occupancy(*raster(path, page), page, printed(name))
        print(f"p. {page}   {rows} cards   {marks} nonblank cells   discrepancies {differences}")
        if differences != ([(16, 16, ".", 0)] if page == 116 else []):
            raise ValueError(f"unexpected ink pattern on p. {page}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    verify(parser.parse_args().pdf)
