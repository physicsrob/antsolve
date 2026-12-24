"""Small public control programs plus the immutable feasibility-study inventory."""

from dataclasses import dataclass
from pathlib import Path

from experiments.deck_credits import historical_benchmark
from experiments.reference.deck import fixed, free

ROOT = Path(__file__).resolve().parents[1]
BENCHMARKS = ROOT / "benchmarks"


@dataclass(frozen=True)
class Case:
    family: str
    name: str
    data: bytes


def widen_geometry(data):
    """Serialize 80-column GW/GE geometry with the extra NEC-81 tag column.

    Only for our fixed wire fixtures. Preserve all control columns verbatim.
    """
    return b"".join(
        line[:2] + b" " + line[2:] if line[:2] in (b"GW", b"GE") else line
        for line in data.splitlines(keepends=True)
    )


def _programs():
    wire = ("GW", 1, 21, 0, 0, -0.25, 0, 0, 0.25, 0.001)
    base = [("CE",), wire, ("GE", 0), ("EX", 0, 1, 11, 0, 1)]
    fr = ("FR", 0, 3, 0, 0, 200, 50)
    rp = ("RP", 0, 5, 1, 0, 0, 0, 45, 0)
    rp2 = ("RP", 0, 3, 2, 0, 45, 15, 30, 60)
    ne = ("NE", 0, 1, 1, 1, 0.1, 0, 0)
    nh = ("NH", 0, 2, 1, 2, 0.12, 0.02, 0.01, 0.02, 0, 0.04)
    xq = ("XQ",)
    ld = ("LD", 0, 1, 11, 11, 10, 0, 0)
    ld2 = ("LD", 0, 1, 4, 4, 5, 0, 0)
    ex = ("EX", 0, 1, 5, 0, 1)
    for name, requests in {
        "fr_rp": [fr, rp],
        "fr_xq_rp": [fr, xq, rp],
        "fr_xq_fr_rp": [fr, xq, fr, rp],
        "fr_ne_xq_rp": [fr, ne, xq, rp],
        "fr_ne_rp": [fr, ne, rp],
        "fr_ne_nh_rp": [fr, ne, nh, rp],
        "multiplicative": [("FR", 1, 3, 0, 0, 200, 1.2), rp],
        "fr_override": [fr, ("FR", 0, 1, 0, 0, 255), xq],
        "rp_xq_rp": [rp, xq, rp2],
        "xq_xq": [xq, xq],
        "electric_magnetic": [ne, nh, rp],
        "plane_cuts": [("XQ", 3)],
        "new_excitation": [xq, ex, xq, rp],
        "loads": [xq, ld, ld2, xq, ld2, xq, ("LD", -1), xq],
        "print_selection": [("PT", 0, 1, 7, 10), ("PQ", 0, 0, 9, 0), xq],
        "suppress": [("PT", -1), rp],
        "kh": [xq, ("KH", 0, 0, 0, 0, 999), xq],
        "next_job": [fr, rp, ("NX",), *base, xq],
    }.items():
        yield name, [*base, *requests, ("EN",)]
    # Nonconsecutive repeated tags distinguish absolute from tag-relative numbers.
    three = [
        ("GW", t, 5, x, 0, -0.12, x, 0, 0.12, 0.001) for t, x in ((9, 0), (2, 0.16), (9, 0.35))
    ]
    yield "repeated_tag", [
        ("CE",),
        *three,
        ("GE", 0),
        ("EX", 0, 9, 8, 0, 1),
        xq,
        ("EX", 0, 0, 13, 0, 1),
        xq,
        ("EN",),
    ]


def cases(dialect):
    """Yield stable names and exact deck bytes, including unsupported jobs."""
    if dialect not in ("free", "fixed", "fixed81"):
        raise ValueError(dialect)
    style = "free" if dialect == "free" else "fixed"
    adjust = widen_geometry if dialect == "fixed81" else bytes
    for family, folder in (
        ("core", BENCHMARKS / ("models" if style == "free" else "fixed")),
        ("height", BENCHMARKS / "heights" / style),
        ("nbs", BENCHMARKS / "nbs" / style),
        ("network", BENCHMARKS / "networks" / style),
    ):
        for path in sorted(folder.glob("*.nec")):
            data = historical_benchmark(family, path.stem, path.read_bytes())
            yield Case(family, path.stem, adjust(data))
    guide = BENCHMARKS / "guide" / f"example1_{style}.nec"
    data = historical_benchmark("guide", "example1", guide.read_bytes())
    yield Case("guide", "example1", adjust(data))
    emit = free if dialect == "free" else fixed
    for name, cards in _programs():
        raw = "".join(emit(c) + "\n" for c in cards).encode("ascii")
        yield Case("control", name, adjust(raw))
