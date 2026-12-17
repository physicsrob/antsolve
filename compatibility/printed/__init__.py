"""Reconstruct a January 1981 listing for research. No historical source is bundled."""

import csv
from dataclasses import dataclass
from pathlib import Path

HERE = Path(__file__).resolve().parent
PDF = "c4c631b86ee6b4f1d4b8d6add4687a515ead0551a6e17b196b78d3361c0dd403"
LISTING = "761bbc392b717201964efbc40bf56e696cb90efe7100850fd84095d3787c51aa"
SOURCES = {
    "nec": "cc22c61ce1bbb5915176d2e48a746857f417c4523a26e6d849b3093d70ce03b0",
    "somnec": "b1fb0852f992363840020dab8639b8d190c024ac5cbd9c707c4b904af9d402e1",
}
ROWS = 8668
SPLIT = 8005
CELLS = 85
CARD = slice(6, 78)


def table(name):
    with (HERE / f"{name}.tsv").open("r", encoding="ascii", newline="") as stream:
        yield from csv.DictReader(stream, delimiter="\t")


@dataclass(frozen=True)
class Block:
    page: int
    row: int
    routine: str
    tag: str
    number: int
    count: int
    x: int
    y_left: int
    y_right: int
    sha256: str

    def addresses(self):
        for offset in range(self.count):
            yield self.row + offset, self.number + offset


def blocks():
    """Read the calibration in source order. Page numbers are one-based PDF indices."""
    for b in table("pages"):
        yield Block(**{k: v if k in {"routine", "tag", "sha256"} else int(v) for k, v in b.items()})


def glyphs(name):
    """Resolve paper positions to a zero-based cell array. The margins count too."""
    seen = set()
    for row in table(name):
        line, cell = int(row["row"]), int(row["cell"])
        n = CELLS * (line - 1) + cell - 1
        if not (1 <= line <= ROWS and 1 <= cell <= CELLS) or n in seen:
            raise ValueError(f"invalid or duplicate {name} address {line}/{cell}")
        seen.add(n)
        yield n, row["glyph"].replace("_", " "), row.get("read", "").replace("_", " ")
