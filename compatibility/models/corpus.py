"""Identity and alternate serialization of the audited public inputs.

These utilities handle only the numeric records used by this corpus. They
are not a general-purpose reader and make no equivalence claim about
coordinates, physical models, omitted nonzero defaults or solver dialects.
"""

import csv
import hashlib
from decimal import Decimal
from functools import cache
from pathlib import Path

from experiments.deck_credits import comments, historical_bytes

HERE = Path(__file__).resolve().parent
GEOMETRY = frozenset("GW GE SP SC SM GM GS GR GX GF GA GH".split())
CARDS = GEOMETRY | frozenset("FR EX EK GN GD LD TL NT RP NE NH PT PQ XQ CP WG PL NX EN ZO KH".split())


def sha(data):
    return hashlib.sha256(data).hexdigest()


def table(name):
    with (HERE / name).open(encoding="utf-8", newline="") as file:
        return list(csv.DictReader(file, delimiter="\t"))


def _credit(case, source):
    """Credit the author where known and locate the source of the reconstruction."""
    key = case["source"]
    where = case["locator"]
    url = source["url"]
    if key == "guide81":
        return comments(
            f"Burke and Poggio, NEC-2 User's Guide, January 1981, p. {where}.",
            f"{url}#page={int(where) + 8}",
        )
    if key == "guide96":
        return comments(
            f"David Pinion, TEST299, NEC-2 User's Guide, 1996 appendix, p. {where}.",
            f"{url}#page={where}",
        )
    if key == "udel":
        return comments(
            "NEC-81 example by Mike Markowski, AB3AP, University of Delaware.", where, url
        )
    if key == "funet":
        origin = {
            "funet-delta": "KC2MK Spider-Delta, ARRL Antenna Handbook, 12-9.",
            "funet-quad": "W7GQ two-element quad, ARRL Antenna Handbook, 12-2.",
        }.get(case["name"])
        location = f"Reconstructed from the FUNET NEC collection, lines {where}."
        return comments(origin, location, url) if origin else comments(location, url)
    if key == "nec81":
        return comments(f"W1JR Yagi, {where} from the Sun-4 NEC-81 distribution.", url)
    if key == "auerbach":
        return comments(f"Auerbach array, p. 236, from {where} in the FUNET NEC collection.", url)
    if key == "tonna":
        return comments(f"Tonna 19-element Yagi, {where} in the FUNET NEC collection.", url)
    if key in ("ra10", "ra20", "ra20x4"):
        return comments(f"Reconstructed from {where} in the FUNET NEC collection.", url)
    raise ValueError(f"unreviewed model source {key}")


@cache
def credits():
    sources = {row["source"]: row for row in table("sources.tsv")}
    return {r["name"]: _credit(r, sources[r["source"]]) for r in table("cases.tsv")}


def historical_free(name):
    """Read the exact input described by cases.tsv after checking its source cards."""
    return historical_bytes(HERE / "free" / (name + ".nec"), credits()[name])


def baseline():
    root = HERE.parents[1] / "benchmarks"
    return (
        sorted(root.glob("models/*.nec"))
        + sorted(root.glob("*/free/*.nec"))
        + [root / "guide" / "example1_free.nec"]
    )


def records(data):
    """Read free numeric records without empty interior comma fields."""
    rows = []
    for line in data.decode("ascii").splitlines():
        code = line[:2]
        if code in ("CM", "CE"):
            continue
        if code not in CARDS:
            raise ValueError(f"unknown card {line!r}")
        fields = line[2:].strip().removesuffix(",")
        if fields and any(not part.strip() for part in fields.split(",")):
            raise ValueError(f"empty field {line!r}")
        values = [Decimal(token) for token in fields.replace(",", " ").split()]
        if len(values) > (9 if code in GEOMETRY else 10) or any(not x.is_finite() for x in values):
            raise ValueError(f"invalid fields {line!r}")
        rows.append((code, *values))
    if not rows or rows[-1][0] != "EN":
        raise ValueError("missing EN")
    return rows


def fingerprint(rows):
    """Retain order, ignore numeric spelling, signed zeros and zero padding."""
    lines = []
    for code, *values in rows:
        while values and not values[-1]:
            values.pop()
        lines.append(" ".join([code, *(format(x.normalize(), "f") if x else "0" for x in values)]))
    return sha(("\n".join(lines) + "\n").encode("ascii"))


def _field(value, integer):
    if integer:
        if value != int(value):
            raise ValueError(f"nonintegral {value}")
        return str(int(value))
    token = format(value.normalize(), "f")
    if "." not in token:
        token += "."
    if len(token) > 10:
        token = format(value.normalize(), "E")
        if "." not in token:
            token = token.replace("E", ".E")
    if len(token) > 10:
        raise ValueError(f"unrepresentable {value}")
    return token


def _card(row, *, fixed):
    code, *values = row
    widths = [4, 5] if code in GEOMETRY else [3, 5, 5, 5]
    tokens = [_field(x, i < len(widths)) for i, x in enumerate(values)]
    if not fixed:
        return " ".join([code, *tokens])
    widths.extend([10] * 7)
    if any(len(t) > w for t, w in zip(tokens, widths)):
        raise ValueError(f"overwide integer {row}")
    return code + "".join(t.rjust(w) for t, w in zip(tokens, widths))


def serialize(rows, title):
    """Use independent comments, explicit real decimals and one record per line."""
    lines = ["CE " + title, *(_card(row, fixed=False) for row in rows)]
    if max(map(len, lines)) > 79:
        raise ValueError("unsafe free-field line length")
    return ("\n".join(lines) + "\n").encode("ascii")


def sun4(data):
    """Serialize the audited records for NEC-81 Sun-4. Preserve CE after NX."""
    rows = iter(records(data))
    lines = [
        line if line[:2] in ("CM", "CE") else _card(next(rows), fixed=True)
        for line in data.decode("ascii").splitlines()
    ]
    return ("\n".join(lines) + "\n").encode("ascii")


def wrapped(data, span):
    """Join only the documented FUNET numeric line spans, including EN."""
    first, last = map(int, span.split("-"))
    lines = []
    for part in data.decode("ascii").splitlines()[first - 1 : last]:
        if part[:2] in CARDS:
            lines.append(part.rstrip())
        elif part.strip() and lines:
            lines[-1] += " " + part.strip()
        else:
            raise ValueError(f"unexpected continuation {part!r}")
    return records(("\n".join(lines) + "\n").encode("ascii"))
