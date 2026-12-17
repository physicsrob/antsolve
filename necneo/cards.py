"""Decode the two NEC input dialects while preserving the source records."""

import math
import re
from dataclasses import dataclass
from typing import Iterator


class DeckError(ValueError):
    """The line and card are retained for both invalid and unsupported cases."""

    def __init__(self, card, reason):
        self.card, self.reason = card, reason
        self.line, self.code = card.line, card.code
        super().__init__(f"line {card.line} ({card.code}): {reason}")

    def __reduce__(self):
        # Exception.args contains the rendered message. A worker must send
        # the actual constructor arguments to reconstruct either error type.
        return type(self), (self.card, self.reason), self.__dict__


class Unsupported(DeckError):
    """This card or combination is outside the candidate implementation."""


@dataclass(frozen=True)
class Card:
    line: int
    code: str
    raw: str
    ints: tuple[int, ...] = ()
    reals: tuple[float, ...] = ()


GEOMETRY = frozenset("GF GW GA GC GH GE GS SM SP SC GX GM GR".split())
SUPPORTED = GEOMETRY | frozenset(
    "CM CE FR LD GN GD EK KH EX NT TL CP PT PQ PL XQ NE NH RP WG NX EN".split()
)
CONTROL = SUPPORTED - GEOMETRY - {"CM", "CE"}
DIALECTS = ("free", "fixed-bz")
INT = re.compile(r"[+-]?[0-9]+\.?")
REAL = re.compile(r"[+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+)(?:[EeDd][+-]?[0-9]+)?")


def _free_fields(line, n):
    """PARSIT treats runs of commas or spaces as one separator."""
    parts = line[2:].partition("!")[0].replace(",", " ").split()
    m = 7 if n == 2 else 6
    if len(parts) > n + m:
        raise ValueError("too many fields")
    parts += ["0"] * (n + m - len(parts))
    quantities = []
    for j, token in enumerate(parts):
        if j < n:
            if not INT.fullmatch(token):
                raise ValueError(f"invalid integer field {j+1}")
            quantities.append(int(token.removesuffix(".")))
            continue
        # These ports insert a point before E in an integer mantissa.
        # They do not make that adjustment for D or a bare signed power.
        # A literal point enables both the D and signed-power forms.
        if "." in token and not REAL.fullmatch(token):
            token = re.sub(r"(?<=[0-9.])([+-][0-9]+)$", r"E\1", token)
        if not REAL.fullmatch(token) or ("D" in token.upper() and "." not in token):
            raise ValueError(f"invalid real field {j+1-n}")
        quantities.append(float(token.upper().replace("D", "E")))
    return tuple(quantities[:n]), tuple(quantities[n:])


def fixed_real(text, places):
    """Decode a processed F10.5 or E10.3, including a missing decimal point."""
    token = text.replace(" ", "") or "0"
    match = re.fullmatch(
        r"([+-]?(?:[0-9]+\.?[0-9]*|\.[0-9]+))(?:(?:[EeDd]([+-]?[0-9]+))|([+-][0-9]+))?",
        token,
    )
    if not match:
        raise ValueError(f"Bad fixed real {text!r}")
    mantissa, explicit, signed = match.groups()
    exponent = int(explicit or signed or 0)
    if "." not in mantissa:
        exponent -= places
    return float(f"{mantissa}e{exponent}")


def _fixed_fields(line, n):
    """Decode the tested Fortran fields. A comma ends a GNU numeric edit early."""
    widths = [3] + [5] * (n - 1) + [10] * (7 if n == 2 else 6)
    cursor = 2
    ints, reals = [], []
    for j, w in enumerate(widths):
        text = line[cursor : cursor + w].ljust(w)
        text, comma, _ = text.partition(",")
        cursor += len(text) + bool(comma)
        token = text.lstrip(" ").replace(" ", "0") or "0"
        if j < n:
            if not re.fullmatch(r"[+-]?[0-9]+", token):
                raise ValueError(f"invalid integer field {j+1}")
            ints.append(int(token))
        else:
            reals.append(fixed_real(token, 5 if n == 2 else 3))
    return tuple(ints), tuple(reals)


def _card(number, raw, dialect):
    key = raw[:2].upper()
    c = Card(number, key, raw)
    width = 80
    if len(raw) > width and raw[width:].strip(" "):
        raise Unsupported(c, f"content beyond column {width}")
    if any(not 32 <= ord(ch) <= 126 for ch in raw):
        raise DeckError(c, "expected printable ASCII")
    if key not in SUPPORTED or (key in ("GH", "PL") and dialect != "free"):
        raise Unsupported(c, "card outside the interpreter")
    if dialect != "free" and raw[:2] != key:
        raise DeckError(c, "fixed card label must be uppercase")
    if key in ("CM", "CE"):
        return c
    n = 2 if key in GEOMETRY else 4
    try:
        if dialect == "free":
            ints, reals = _free_fields(raw[:width], n)
        else:
            ints, reals = _fixed_fields(raw[:width], n)
    except (ValueError, OverflowError) as e:
        raise DeckError(c, str(e)) from e
    if any(abs(i) > 2147483647 for i in ints) or not all(map(math.isfinite, reals)):
        raise DeckError(c, "out-of-range value")
    if key == "GE" and ints[1] and dialect != "free":
        raise Unsupported(c, "geometry plot requires the free dialect")
    return Card(number, key, raw, ints, reals)


def _require(card, ok, reason, error=Unsupported):
    if not ok:
        raise error(card, reason)


def read_cards(source: bytes, dialect: str) -> Iterator[Card]:
    """Decode records lazily, so the earliest erroneous card wins."""
    if b"\r" in source.replace(b"\r\n", b""):
        raise DeckError(Card(1, "??", ""), "expected LF or CRLF records")
    for number, raw in enumerate(source.splitlines(), 1):
        try:
            yield _card(number, raw.decode("ascii"), dialect)
        except UnicodeError as exc:
            raise DeckError(Card(number, "??", ""), "expected ASCII input") from exc
