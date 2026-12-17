"""Tiny fixed-column examples for the wire-only part of CONECT."""

from dataclasses import dataclass
from decimal import Decimal
from pathlib import Path

from compatibility.lineage.cards import fixed_records
from compatibility.models import corpus

HERE = Path(__file__).resolve().parent
MODES = ((-1, "minus"), (0, "zero"), (1, "plus"))
ORIGIN = (0, 0, 0)
TOP = (0, 0, 5)


@dataclass(frozen=True)
class Case:
    name: str
    wires: tuple
    ge: int = 0
    gx: int = 0
    drive: int = 0
    error: str = "-"
    tags: tuple = ()

    @property
    def n(self):
        return sum(w[0] for w in self.wires) * (4 if self.gx == 101 else 2 if self.gx else 1)

    def deck(self):
        """Emit only the reviewed suite. Limit execution to isolated vertical controls."""
        if self.ge not in (-1, 0, 1) or self.gx not in (0, 1, 100, 101) or not 1 <= self.n <= 5:
            raise ValueError("unexpected geometry")
        rows = []
        tags = self.tags or tuple(range(1, len(self.wires) + 1))
        for tag, (count, p, q) in zip(tags, self.wires, strict=True):
            if not 1 <= count <= 5 or p == q or len(p) != 3 or len(q) != 3:
                raise ValueError("unexpected wire")
            rows.append(("GW", tag, count, *(Decimal(str(x)) for x in (*p, *q)), Decimal(".002")))
        if self.gx:
            if self.wires != ((1, (1, 0, 1), (1, 0, 2)),):
                raise ValueError("unexpected reflection")
            rows.append(("GX", 10, self.gx))
        rows.append(("GE", self.ge))
        if self.drive:
            # All energized fixtures are monotone, contiguous verticals.
            # A single source drives a valid end on the first tag.
            if (
                tags[0] != 1
                or self.gx
                or self.error != "-"
                or self.n != 5
                or self.drive not in (1, self.wires[0][0])
            ):
                raise ValueError("unexpected drive")
            if self.wires != ((5, TOP, ORIGIN),):
                z = self.wires[0][1][2]
                if z < 0 or z > 0.002:
                    raise ValueError("unexpected base")
                for count, p, q in self.wires:
                    if p != (0, 0, z) or q[:2] != (0, 0) or not 0.99 < (q[2] - z) / count < 1.01:
                        raise ValueError("unexpected driven shape")
                    z = q[2]
            rows.extend(
                [
                    ("GN", 1),
                    ("FR", 0, 1, 0, 0, Decimal(15)),
                    ("EX", 0, 1, self.drive, 0, Decimal(1)),
                    ("XQ",),
                ]
            )
        rows.append(("EN",))
        rows = [(code, *map(Decimal, fields)) for code, *fields in rows]
        lines = ["CE Wire contact probe"]
        for r in rows:
            text = corpus._card(r, fixed=True)
            if r[0] in corpus.GEOMETRY:
                if text[2] != " ":
                    raise ValueError("overwide I3")
                text = text[:2] + text[3:]
            lines.append(text)
        data = ("\n".join(lines) + "\n").encode("ascii")
        if corpus.fingerprint(rows) != corpus.fingerprint(fixed_records(data)):
            raise ValueError("fixed record mismatch")
        return data


def cases():
    vertical = ((5, ORIGIN, TOP),)
    near = ((5, (0, 0, 0.0006), (0, 0, 5.0006)),)
    mirror = ((1, (1, 0, 1), (1, 0, 2)),)
    for ge, label in MODES:
        yield Case("vertical-" + label, vertical, ge, drive=1)
        yield Case("near-" + label, near, ge, drive=1)
        yield Case(
            "level-" + label, ((1, ORIGIN, (1, 0, 0)),), ge, error="in_plane/1" if ge == 1 else "-"
        )
        yield Case("pair-" + label, ((1, (0, 0, 1), ORIGIN), (1, ORIGIN, (1, 0, 1))), ge)
        yield Case("mirror-" + label, mirror, ge, 1, error="below/2" if ge == 1 else "-")
    yield Case("mirror-x", mirror, 1, 100)
    yield Case("mirror-xz-minus", mirror, -1, 101)
    yield Case("mirror-xz-zero", mirror, 0, 101)
    yield Case("descending", ((5, TOP, ORIGIN),), 1, drive=5)
    yield Case("snap-resplit", ((5, ORIGIN, (0, 0, 5.0006)),), 1, drive=1)
    junction = (0, 0, 1.0006)
    yield Case(
        "snap-control",
        ((1, ORIGIN, junction), (4, junction, (0, 0, 5.0006))),
        1,
        drive=1,
        tags=(1, 1),
    )
    for label, z in (("inside", 0.00099999), ("nominal", 0.001), ("outside", 0.00100001)):
        yield Case("edge-" + label, ((5, (0, 0, z), (0, 0, round(z + 5, 8))),), 1, drive=1)
    # The horizontal segment length is exactly one metre at all heights.
    for label, z, error in (
        ("negative", -0.001, "below/1"),
        ("low", -0.000999, "in_plane/1"),
        ("positive", 0.001, "in_plane/1"),
        ("clear", 0.001001, "-"),
    ):
        yield Case("level-" + label, ((1, (0, 0, z), (1, 0, z)),), 1, error=error)
    yield Case("negative-snap", ((1, (0, 0, -0.0006), (0, 0, 0.9994)),), 1)
    left = (1, (-1, 0, 0), ORIGIN)
    right = (1, ORIGIN, (1, 0, 0))
    yield Case("straight", (left, right))
    yield Case("reverse", (left, (1, (1, 0, 0), ORIGIN)))
    for label, y, z in (
        ("inside", 0.000999, 0),
        ("equal", 0.001, 0),
        ("outside", 0.001001, 0),
        ("axis", 0.0009, 0),
        ("skew", 0.00054, 0.00072),
        ("average", 0.0008, 0),
    ):
        yield Case("gap-" + label, (left, (1, (0, y, z), (1, y, z))))
    mean = (0, 0.0004, 0)
    yield Case("mean-control", ((1, (-1, 0, 0), mean), (1, mean, (1, 0.0008, 0))))
    for label, (a, b, c) in (
        ("tee", (0, 0, 0)),
        ("tee-offset", (0, 0.0002, 0.0007)),
        ("tee-control", (0.0003, 0.0003, 0.0003)),
    ):
        yield Case(
            label,
            ((1, (-1, 0, 0), (0, a, 0)), (1, (0, b, 0), (1, 0, 0)), (1, (0, c, 0), (0, 1, 0))),
        )
    yield Case("tap", ((2, (-1, 0, 0), (1, 0, 0)), (1, ORIGIN, (0, 1, 0))))
    for n, label in ((1, "middle"), (2, "node")):
        yield Case("cross-" + label, ((n, (-1, 0, 0), (1, 0, 0)), (n, (0, -1, 0), (0, 1, 0))))
    # One directed hit only. Never request a matrix or an excitation.
    long = (1, (0, 0.0015, 0), (2, 0.0015, 0))
    yield Case("short-first", (left, long))
    yield Case("long-first", (long, left), error="connection/0", tags=(2, 1))
