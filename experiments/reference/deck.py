"""Fixture-only parser/renderer for a single wire job. No general NEC claim."""

import math
import re

from .models import Model, Wire


def real_token(value, digits):
    # Choose by card position, not the Python type. Some Fortran readers
    # apply implied decimal places even to delimited fields such as RP steps.
    s = (repr(float(value)) if digits == 17 else format(value, f".{digits}g")).upper()
    mantissa, e, exponent = s.partition("E")
    if "." not in mantissa:
        mantissa += "."
    return mantissa + e + exponent


def free(card):
    integers = 2 if card[0] in ("GW", "GE") else 4
    for digits in range(17, 5, -1):
        fields = [str(x) if k <= integers else real_token(x, digits) for k, x in enumerate(card)]
        line = " ".join(fields)
        if len(line) <= 80:
            return line
    raise ValueError("Fixture would require excessive rounding")


def free_records(cards):
    """Fit card widths first, then use one spelling per shared endpoint.

    A line with fewer significant digits can otherwise disconnect a closed
    loop after parsing. Select only shorter spellings so no line can grow.
    """
    records, spelling = [], {}
    for card in cards:
        line = free(card)
        if card[0] != "GW":
            records.append((line, ()))
            continue
        fields = line.split()
        points = (card[3:6], card[6:9])
        keys = [(p, axis) for p in points for axis in range(3)] + [("radius", card[9])]
        for key, token in zip(keys, fields[3:], strict=True):
            if key not in spelling or len(token) < len(spelling[key]):
                spelling[key] = token
        records.append((" ".join(fields[:3]), keys))
    for line, keys in records:
        yield " ".join((line, *(spelling[key] for key in keys)))


def short_float(value):
    for digits in range(10, 0, -1):
        s = format(value, f".{digits}G")
        mantissa, e, power = s.partition("E")
        if mantissa.startswith("-0."):
            mantissa = "-" + mantissa[2:]
        if mantissa.startswith("0."):
            mantissa = mantissa[1:]
        if "." not in mantissa:
            mantissa += "."
        s = mantissa + e + power
        if len(s) <= 10:
            return s.rjust(10)
    raise ValueError("Out of range")


def fixed(card):
    key, *data = card
    if key == "EN":
        return key
    num = 2 if key in ("GW", "GE") else 4
    ints = "".join(f"{int(x):{3 if i == 0 else 5}}" for i, x in enumerate(data[:num]))
    line = key + ints + "".join(short_float(v) for v in data[num:])
    if len(line) > 80:
        raise ValueError("Bad field width")
    return line


def fixed_real(text, places):
    """Decode blank-null F10.5 or E10.3, including a missing decimal point."""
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


def fields(line, style, extra=()):
    key = line[:2].upper()
    if key not in ("GW", "GE", "EX", "EK", "LD", "GN", "FR", "RP", "EN") and key not in extra:
        raise ValueError(f"Out of fixture subset: {key}")
    n = 2 if key in ("GW", "GE") else 4
    m = 7 if n == 2 else 6
    if style == "fixed":
        line = line.ljust(80)
        cuts = [2, 5] + list(range(10, 5 * n + 1, 5)) + list(range(5 * n + 10, 81, 10))
        values = [line[a:b].replace(" ", "") or "0" for a, b in zip(cuts, cuts[1:])]
        return (
            key,
            [int(x) for x in values[:n]],
            [fixed_real(x, 5 if n == 2 else 3) for x in values[n:]],
        )
    elif style == "free":
        if line[2:].lstrip().startswith(",") or ",," in line[2:].replace(" ", ""):
            raise ValueError("Omitted middle fields outside the fixture subset")
        values = line[2:].replace(",", " ").split()
    else:
        raise ValueError(style)
    if len(values) > n + m:
        raise ValueError("Too many fields")
    values += ["0"] * (n + m - len(values))
    return (
        key,
        [int(x) for x in values[:n]],
        [float(x.upper().replace("D", "E")) for x in values[n:]],
    )


def parse(text, style):
    wires = []
    drives = []
    loads = []
    ground = -1
    soil = (13.0, 0.005)
    ek = False
    freq = None
    ge = None
    pattern = None
    end = False
    for ln, line in enumerate(text.splitlines(), 1):
        if not line.strip():
            continue
        if end:
            raise ValueError("Trailing job")
        if line[:2] in ("CM", "CE"):
            continue
        if len(line) > 80:
            raise ValueError(f"Overlong card on line {ln}")
        key, i, f = fields(line, style)
        if not all(map(math.isfinite, f)):
            raise ValueError("Non-finite card value")
        if key not in ("GE", "GW") and ge is None:
            raise ValueError("Control card before GE")
        if pattern is not None and key != "EN":
            raise ValueError("Multiple jobs")
        if key == "GW":
            if ge is not None or i[0] < 1 or i[1] < 1 or f[6] <= 0 or f[:3] == f[3:6]:
                raise ValueError("Bad wire")
            wires.append(Wire(*i, tuple(f[:3]), tuple(f[3:6]), f[6]))
        elif key == "GE":
            if not wires or ge is not None or i[1] or any(f):
                raise ValueError("Unsupported GE")
            ge = i[0]
        elif key == "GN":
            if ground != -1 or i[0] not in (0, 1, 2) or any(i[1:]) or any(f[2:]):
                raise ValueError("Unsupported ground setting")
            if i[0] != 1 and (f[0] <= 0 or f[1] < 0):
                raise ValueError("Expected positive permittivity and nonnegative conductivity")
            ground = i[0]
            if ground != 1:
                soil = tuple(f[:2])
        elif key == "EK":
            if i[0] not in (-1, 0) or any(i[1:]) or any(f):
                raise ValueError("Unsupported EK fields")
            ek = i[0] == 0
        elif key == "FR":
            if i != [0, 1, 0, 0] or freq is not None or f[0] <= 0 or any(f[1:]):
                raise ValueError("Only one frequency")
            freq = f[0]
        elif key == "LD":
            count = sum(w.n for w in wires if not i[1] or w.tag == i[1])
            if (
                i[0] not in (0, 5)
                or not count
                or any(f[3:])
                or not ((i[2], i[3]) == (0, 0) or 1 <= i[2] <= i[3] <= count)
                or (i[0] == 5 and (f[0] <= 0 or any(f[1:3])))
            ):
                raise ValueError("Unsupported load or wire range")
            loads.append((*i, *f[:3]))
        elif key == "EX":
            count = sum(w.n for w in wires if w.tag == i[1])
            if (
                i[0] != 0
                or i[3]
                or any(f[2:])
                or not any(f[:2])
                or not 1 <= i[2] <= count
                or any(t == i[1] and s == i[2] for t, s, _ in drives)
            ):
                raise ValueError("Expected distinct nonzero tagged voltage sources")
            drives.append((i[1], i[2], complex(*f[:2])))
        elif key == "RP":
            pattern = (i, f)
        elif key == "EN":
            if any(i) or any(f):
                raise ValueError("Expected an empty EN")
            end = True
    nt = 61 if ground == -1 else 31
    if not (
        wires
        and drives
        and freq
        and end
        and ge == int(ground != -1)
        and pattern == ([0, nt, 60, 0], [0, 0, 3, 6, 0, 0])
    ):
        raise ValueError("Not a single standard pattern fixture")
    return Model(tuple(wires), tuple(drives), freq, ground, tuple(loads), ek, soil)


def legacy_port(tag, segment, voltage, current):
    """Traditional input-parameters numerical row. Standard exponent range only."""
    z = voltage / current
    values = [v for q in (voltage, current, z, 1 / z) for v in (q.real, q.imag)]
    values.append(0.5 * (voltage * current.conjugate()).real)
    line = f"{tag:6d}{segment:6d}" + "".join(f"{v:12.5E}" for v in values)
    if len(line) != 120:
        raise ValueError("Out of supported report range")
    return line


def read_port(line):
    if len(line) != 120:
        raise ValueError("Expected exact input table widths")
    return int(line[:6]), int(line[6:12]), [float(line[i : i + 12]) for i in range(12, 120, 12)]
