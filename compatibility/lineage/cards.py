"""Read only the public 1981 transcriptions and the small diagnostic decks below."""

import csv
from decimal import Decimal
from pathlib import Path

from compatibility.models import corpus
from experiments.deck_credits import historical_bytes

HERE = Path(__file__).resolve().parent
# Keep the audited input bytes pinned before any legacy process sees them.
PRINTED = {
    "guide01-04": (97, "9d7924b09dfdd1cd71b15eee99e079005551660fde1e75f3a190d13c97d57d12"),
    "guide05": (116, "533a50a806e94b30fbb511ffe1ace2512f93522c3673cbb0a934b44b612dd865"),
    "guide06": (124, "37bfff1035c8b764138f0820f245b0409289d15358557afee4611fcc1f9fdddc"),
    "guide07-08": (134, "1e55b4a40e36a3fa51ca902e4da4c21fd9fe46ce1097d3fc2c9bd649fe2cdc50"),
    "guide09": (144, "2fc6e9fcc3332beacf5ed50ae016a24b1effad73beceb54be51f558455bd3512"),
    "guide10": (157, "427101e730917058dbe6f0903de2dc1ce9e8e663675d1c54669ca3526b62c485"),
}
COMMENTS = (b"CM", b"CE")
AMBIGUOUS = b"TL  5    3    6    4    50."
ECHO = b"TL  5    3    6    4   -50."


def printed(name):
    data = historical_bytes(HERE / "printed" / (name + ".nec"), corpus.credits()[name])
    if corpus.sha(data) != PRINTED[name][1]:
        raise ValueError(f"transcription changed for {name}")
    return data


def fixed_records(data):
    """Independently check field boundaries on pp. 97 through 144.

    These records have right-aligned integers and exponents. They need
    neither interior blank handling nor a nonzero implied decimal.
    """
    for line in data.splitlines():
        if line.startswith(COMMENTS):
            continue
        if len(line) > 80 or b"," in line:
            raise ValueError("expected fixed columns")
        card = line[:2].decode("ascii")
        geometry = card in corpus.GEOMETRY
        widths = [3, 5] if geometry else [3, 5, 5, 5]
        fields = []
        start = 2
        for width in widths + [10] * (7 if geometry else 6):
            text = line[start : start + width].decode("ascii").ljust(width)
            start += width
            value = Decimal(text.strip() or "0")
            if width < 10 and text.strip() and not text.lstrip().lstrip("-").isdigit():
                raise ValueError(f"misplaced integer in {line!r}")
            if width == 10 and "E" in text and text.endswith(" "):
                raise ValueError(f"misplaced exponent in {line!r}")
            if width == 10 and value and "." not in text:
                raise ValueError(f"implied decimal in {line!r}")
            fields.append(value)
        yield (card, *fields)


def guides():
    """Check against the independent free-field corpus, retaining the comment layout."""
    cases = {case["name"]: case for case in corpus.table("cases.tsv")}
    for name, (page, _) in PRINTED.items():
        case = cases[name]
        ink = printed(name)
        if name == "guide05" and ink.count(AMBIGUOUS) != 1:
            raise ValueError("expected the single ambiguous transmission line")
        fixed = ink.replace(AMBIGUOUS, ECHO)
        records = corpus.records(fixed) if name == "guide10" else fixed_records(fixed)
        free = corpus.historical_free(name)
        if (case["source"], int(case["locator"])) != ("guide81", page):
            raise ValueError(f"wrong edition or page for {name}")
        if (
            corpus.sha(free) != case["free_sha256"]
            or corpus.fingerprint(records) != case["records_sha256"]
        ):
            raise ValueError(f"guide input mismatch for {name}")
        rows = iter(row for row in free.splitlines() if not row.startswith(COMMENTS))
        control = b"".join(
            (line if line.startswith(COMMENTS) else next(rows)) + b"\n"
            for line in fixed.splitlines()
        )
        if (
            next(rows, None) is not None
            or corpus.fingerprint(corpus.records(control)) != case["records_sha256"]
        ):
            raise ValueError(f"control input mismatch for {name}")
        yield name, int(case["jobs"]), control, fixed, ink


def checkpoints():
    """Reuse observation locations and substitute 1981 printings for all 1996 values."""
    with (HERE / "guide81.tsv").open(encoding="ascii", newline="") as file:
        replacements = {r["id"]: r for r in csv.DictReader(file, delimiter="\t")}
    for item in corpus.table("published.tsv"):
        if item["name"] in PRINTED:
            if item["source"] == "guide96":
                item.update(replacements.pop(item["id"]), source="guide81")
            if item["source"] != "guide81":
                raise ValueError("unexpected checkpoint source")
            yield item
    if replacements:
        raise ValueError("missing published observation locations")


def _wire(x="0.", x2="0.", segments="    7", voltage="1.", taper=False):
    """One 7-segment dipole with the feed at absolute segment 4."""
    geometry = "".join(s.rjust(10) for s in (x, "0.", "-.25", x2, "0.", ".25"))
    # End the final field at column 79 to stay inside the free reader buffer.
    radius = "       0.\nGC  0    0        1.      .001      .001" if taper else "     .001"
    return (
        f"CE Field test\nGW  0{segments}{geometry}{radius}\nGE\n"
        f"EX  0    0    4    0{voltage:>10}\nXQ\nEN\n"
    ).encode("ascii")


def probes():
    return {
        "base": _wire(),
        "zero": _wire("0.00000000"),
        "minus": _wire("-.00000000"),
        "trailing": _wire(segments="   7 "),
        "exponent": _wire(voltage="1.E+1 "),
        "implicit": _wire("1", "1", voltage="1"),
        "explicit-small": _wire(".00001", ".00001", voltage=".001"),
        "explicit-unit": _wire("1.", "1."),
        "gc": _wire(taper=True),
        "sc": (
            b"CE Field test\nSP  0    1        0.        0.        0.        .1        0.        0.\n"
            b"SC  0    0        .1        .1        0.\nGE\nEX  1    1    1\nRP  0    1    1 1000\nEN\n"
        ),
    }
