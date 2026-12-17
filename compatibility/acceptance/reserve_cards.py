"""Lossless numeric serialization for the independent historical replay.

These routines consume already decoded Decimal records. They share no
input reader or conversion code with the candidate. All rows retain their
numeric fields and order except the explicitly recorded host directive.
"""

from dataclasses import dataclass
from decimal import Decimal
import math
import re

from ..models import corpus

GEOMETRY = corpus.GEOMETRY | {"GC"}
_LABEL = "CE NEC-2 qualification"


class Inapplicable(ValueError):
    """An original record cannot be represented in the target profile."""


@dataclass(frozen=True)
class Card:
    code: str
    ints: tuple[int, ...]
    reals: tuple[Decimal, ...]

    @classmethod
    def parse(cls, row):
        code, *values = row
        if code not in corpus.CARDS | {"GC"}:
            raise Inapplicable("unknown numeric card")
        n = 2 if code in GEOMETRY else 4
        width = 9 if n == 2 else 10
        if len(values) > width:
            raise Inapplicable("too many input fields")
        values += [Decimal(0)] * (width - len(values))
        if not all(isinstance(v, Decimal) and v.is_finite() for v in values):
            raise Inapplicable("nonfinite or undecoded field")
        if any(v != v.to_integral_value() or abs(v) > 2147483647 for v in values[:n]):
            raise Inapplicable("invalid integer field")
        if any(not math.isfinite(float(v)) or (v and not float(v)) for v in values[n:]):
            raise Inapplicable("real field outside binary64 range")
        return cls(code, tuple(map(int, values[:n])), tuple(values[n:]))


def calculation(rows):
    """Drop only xnec2c's reference impedance for its external SWR meter."""
    cards = []
    for row in rows:
        card = Card.parse(row)
        if card.code == "ZO":
            if card.ints[0] <= 0 or any(card.ints[1:] + card.reals):
                raise Inapplicable("unrecognized host directive fields")
        else:
            cards.append(card)
    return cards


def fingerprints(rows):
    """Conservative identity tests independent of titles and numeric spelling."""
    cards = calculation(rows)
    numeric = [(c.code, *(Decimal(i) for i in c.ints), *c.reals) for c in cards]
    return {
        "records": corpus.fingerprint(numeric),
        "geometry": corpus.fingerprint(r for r in numeric if r[0] in GEOMETRY and r[0] != "GE"),
    }


def _spell(value, width, *, fixed=False, compact=False):
    """Use an explicit decimal point, even for integer mantissas and zero."""
    if not value:
        return "-0." if value.is_signed() else "0."
    sign = "-" if value.is_signed() else ""
    plain = format(value.copy_abs(), "f")
    if "." in plain:
        plain = plain.rstrip("0")
    else:
        plain += "."
    if len(sign + plain) <= width and not compact:
        return sign + plain
    # Move the decimal point instead of rounding to the field width.
    digits = "".join(map(str, value.as_tuple().digits)).rstrip("0")
    if len(sign + digits) + 1 > width:
        raise Inapplicable("real cannot fit without rounding")
    options = [sign + plain.removeprefix("0")]
    signed_exponents = []
    for i in range(len(digits) + 1):
        power = value.adjusted() + 1 - i
        coefficient = digits[:i] + "." + digits[i:]
        options.append(sign + coefficient + (f"E{power}" if power else ""))
        if fixed and power < 0:
            # Both F10.5 and E10.3 allow the sign to introduce the power.
            signed_exponents.append(sign + coefficient + str(power))
    shortest = min(options, key=len)
    if len(shortest) > width and signed_exponents:
        shortest = min(signed_exponents, key=len)
    if len(shortest) > width:
        raise Inapplicable("real cannot fit without rounding")
    return shortest


def _check(line, card, fixed):
    """Read the emitted bytes independently, including signed real zeros."""
    if len(line) > 80 or line[:2] != card.code:
        raise Inapplicable("record exceeds historical input width")
    n = len(card.ints)
    if fixed:
        fields = []
        pos = 2
        for size in [3] + [5] * (n - 1) + [10] * len(card.reals):
            text = line[pos : pos + size]
            if len(text) != size or " " in text.lstrip():
                raise Inapplicable("fixed column boundary changed")
            fields.append(text.strip())
            pos += size
    else:
        fields = line[2:].split()
        fields += ["0"] * max(0, n - len(fields))
        fields += ["0."] * (n + len(card.reals) - len(fields))
        if any(len(text) > 20 for text in fields):
            raise Inapplicable("free token exceeds PARSIT storage")
    if tuple(map(int, fields[:n])) != card.ints:
        raise Inapplicable("integer changed in conversion")
    for expected, token in zip(card.reals, fields[n:], strict=True):
        if fixed and "E" not in token:
            token = re.sub(r"(?<=[.0-9])(-[0-9]+)$", r"E\1", token)
        actual = Decimal(token)
        if "." not in token or actual != expected or actual.is_signed() != expected.is_signed():
            raise Inapplicable("real changed in conversion")


def _record(card, fixed):
    integers = list(map(str, card.ints))
    numbers = [_spell(v, 10 if fixed else 20, fixed=fixed) for v in card.reals]
    if fixed:
        widths = [3] + [5] * (len(integers) - 1) + [10] * len(numbers)
        fields = integers + numbers
        if any(len(v) > w for v, w in zip(fields, widths, strict=True)):
            raise Inapplicable("integer exceeds fixed field width")
        line = card.code + "".join(v.rjust(w) for v, w in zip(fields, widths, strict=True))
    else:
        fields = integers + numbers
        while fields and fields[-1] in ("0", "0."):
            fields.pop()
        line = " ".join((card.code, *fields))
        if len(line) > 80:
            # A short exact exponent can save a long fixed-point field.
            short = [_spell(Decimal(t), 20, compact=True) for t in fields[len(integers) :]]
            line = " ".join((card.code, *integers, *short))
    _check(line, card, fixed)
    return line


def serialize(rows, profile):
    """Return runnable ASCII bytes and a human-readable conversion recipe."""
    if profile not in ("fixed", "free"):
        raise ValueError("expected fixed or free")
    rows = list(rows)
    fixed = profile == "fixed"
    cards = calculation(rows)
    if not cards or cards[-1].code != "EN":
        raise Inapplicable("missing explicit EN")
    form = "I3/I5 and right-aligned F10.5 or E10.3" if fixed else "space-delimited PARSIT"
    recipe = f"Original order, comments replaced by CE, explicit decimal points, {form}."
    if len(rows) != len(cards):
        recipe += " Omit ZO, the host SWR measurement reference."
    records = [_LABEL] + [_record(card, fixed) for card in cards]
    return ("\n".join(records) + "\n").encode("ascii"), recipe
