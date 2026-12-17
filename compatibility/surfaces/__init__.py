"""Additional pinned fixed-column cases for the historical NEC-2 comparison."""

from dataclasses import dataclass
from pathlib import Path
import re

from compatibility.fortran.driver import Guarded
from compatibility.historical.replay import MODELS_SHA
from compatibility.lineage.cards import fixed_records
from compatibility.models import corpus

HERE = Path(__file__).resolve().parent
ADDITIONS = {"test299", "funet-lpda", "funet-quad"} | {f"udel-patch{i:02}" for i in range(1, 11)}
GEOM = {"GW", "GE", "GS", "SM", "SP", "SC"}
ALLOWED = GEOM | {"FR", "EX", "RP", "PT", "TL", "GN", "NE", "XQ", "EN"}


@dataclass(frozen=True)
class Plan:
    n: int
    m: int
    controls: tuple
    mhz: tuple
    feeds: tuple
    terminals: tuple
    sections: tuple
    range_m: int

    @property
    def equations(self):
        return self.n + 2 * self.m


def fixed(data, model):
    """The case inventory and free records are both pinned. Require lossless I3."""
    if corpus.sha(data) != model["free_sha256"]:
        raise ValueError(f"public model changed: {model['name']}")
    deck = re.sub(rb"(?m)^(GW|GE|GS|SP|SM|SC) ", rb"\1", corpus.sun4(data))
    if corpus.fingerprint(fixed_records(deck)) != model["records_sha256"]:
        raise ValueError("I3 conversion changed numeric values")
    return deck


def clearance(wires, faces):
    """Rule out automatic mixed joins for these separated, non-touching geometries."""
    for count, p, q in wires:
        slen = sum(abs(a - b) for a, b in zip(p, q)) / count / 1000
        for face in faces:
            # Separation of axis-aligned bounds is a lower bound on the
            # L1 distance from any wire endpoint to any generated center.
            if not any(
                max(coord) < min(a, b) - slen or min(coord) > max(a, b) + slen
                for a, b, coord in zip(p, q, zip(*face))
            ):
                raise Guarded("possible wire and patch contact")


def inspect(deck):
    """Preflight only the known single-job cases. No transforms except one wire scale."""
    rows = list(fixed_records(deck))
    cards = [r[0] for r in rows]
    reasons = []
    if "PL" in cards:
        reasons.append("PL outside 1981")
    n = sum(int(r[2]) for r in rows if r[0] == "GW")
    if n > 300:
        reasons.append(f"{n} wire segments exceed 300")
    if reasons:
        raise Guarded(" and ".join(reasons))
    if (
        set(cards) - ALLOWED
        or any(cards.count(k) != 1 for k in ("GE", "FR", "RP", "EN"))
        or cards[-1] != "EN"
        or set(cards[: cards.index("GE")]) - GEOM
        or set(cards[cards.index("GE") + 1 :]) & GEOM
    ):
        raise Guarded("unexpected card or job sequence")
    wires = []
    faces = []
    tags = {}
    m = 0
    offset = 0
    for i, r in enumerate(rows):
        code, a, b, *v = r
        a, b = int(a), int(b)
        if code == "GW":
            if b < 1 or v[-1] <= 0 or a in tags or a <= 0 or v[:3] == v[3:6]:
                raise Guarded("unexpected wire")
            tags[a] = (offset, b)
            offset += b
            wires.append((b, v[:3], v[3:6]))
        elif code in ("SM", "SP"):
            if rows[i + 1][0] != "SC":
                raise Guarded("missing SC")
            if code == "SM" and min(a, b) > 0:
                m += a * b
            elif code == "SP" and a == 0 and b in (1, 2, 3):
                m += 1
            else:
                raise Guarded("unexpected surface shape")
            p, q = v[:3], v[3:6]
            tail = rows[i + 1][3:]
            u = tail[:3]
            face = [p, q, u]
            if code == "SM" or b == 1:
                face.append([x + z - y for x, y, z in zip(p, q, u)])
            elif b == 3:
                face.append(tail[3:6])
            faces.append(face)
    if m and "GS" in cards:
        raise Guarded("scaled surface")
    if not 1 <= n + m <= 300 or n + 2 * m > 600 or n + 3 * m > 900:
        raise Guarded("geometry or current capacity")
    if (n + 2 * m) ** 2 > 90000 or 2 * (n + 2 * m) > 4000:
        raise Guarded("matrix capacity")
    if len(wires) > 9:
        raise Guarded("wire junction outside reviewed subset")
    clearance(wires, faces)

    def segment(tag, ordinal):
        if tag not in tags or not 1 <= ordinal <= tags[tag][1]:
            raise Guarded("invalid port")
        return tags[tag][0] + int(ordinal)

    ports = {}
    feeds = []
    angles = 0
    for code, *r in rows:
        if code == "EX":
            if r[3]:
                raise Guarded("source normalization")
            if r[0] == 0:
                feeds.append((int(r[1]), segment(r[1], r[2])))
            elif r[0] in (1, 2) and min(r[1:3]) >= 1 and not angles:
                angles = int(r[1] * r[2])
            else:
                raise Guarded("unknown excitation")
        elif code == "TL":
            if r[4] >= 0:
                raise Guarded("expected crossed TL")
            for tag, order in (r[:2], r[2:4]):
                ports[segment(tag, order)] = int(tag)
        elif code == "GN" and r[0] != 1:
            raise Guarded("unexpected ground")
        elif code == "PT" and r[0] != -1:
            raise Guarded("unexpected current selection")
    driven = {idx for _, idx in feeds}
    if len(feeds) > 10 or len(ports.keys() | driven) > 30 or cards.count("TL") > 30:
        raise Guarded("network capacity")
    if bool(feeds) == bool(angles) or angles > 3:
        raise Guarded("unexpected excitation group")
    terminals = tuple(
        (tag, i) for d in (False, True) for i, tag in ports.items() if (i in driven) == d
    )
    _, mul, nf, _, _, freq, step, *_ = rows[cards.index("FR")]
    if mul or not 0 <= nf <= 3 or freq <= 0 or step < 0:
        raise Guarded("unexpected frequency range")
    mhz = tuple(freq + step * j for j in range(int(nf) or 1))
    _, mode, nt, np, flags, *p = rows[cards.index("RP")]
    if flags not in (0, 1000, 1001) or mode not in (0, 1) or min(nt, np) < 1 or nt * np > 1369:
        raise Guarded("unexpected radiation request")
    sizes = [("feed", len(feeds)), ("wire", 0 if "PT" in cards else n), ("patch", m)]
    if "NE" in cards:
        _, _, x, y, z, *_ = rows[cards.index("NE")]
        if min(x, y, z) < 1 or x * y * z > 81:
            raise Guarded("unexpected near field request")
        sizes.append(("NE", int(x * y * z)))
    sizes.append(("ground" if mode else "pattern", int(nt * np)))
    sections = tuple((kind, count) for kind, count in sizes if count) * (angles or 1)
    controls = tuple(cards[cards.index("GE") + 1 :])
    return Plan(
        n, m, controls, mhz, tuple(feeds), terminals, sections, int(p[4]) if mode == 0 else 0
    )


def models():
    if corpus.sha((corpus.HERE / "cases.tsv").read_bytes()) != MODELS_SHA:
        raise ValueError("unreviewed model index")
    return corpus.table("cases.tsv")
