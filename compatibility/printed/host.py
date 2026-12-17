"""Limit CDC-to-GNU changes to storage interfaces, input blanks, the clock and display."""

import re

from compatibility.fortran.build import sha
from . import SOURCES

# One-based source card numbers. A second 6 in QDSRC would leave two jumps to 8
# unresolved. Preserve that ambiguous glyph in the transcription and repair it here.
LABEL = 6459
PRNT = range(5207, 5223, 3)
TEST = slice(7757, 7773)
CAPACITY = (26, 68, 3879, 4170)
EDIT = re.compile(r"(\d+)H|\d*E\d+\.\d+")


def label_argument(line):
    """GNU cannot fit a CDC ten-character word in a numeric eight-byte argument."""
    hit = re.search(r",(\d+)H(.*),(\d+)\)$", line)
    if not hit or int(hit[1]) != len(hit[2]) or hit[1] != hit[3] or "'" in hit[2]:
        raise ValueError("unexpected PRNT literal")
    length = int(hit[1])
    padded = hit[2].ljust(10 * ((length + 9) // 10))
    return f"{line[:hit.start()]},'{padded}',{length})"


def scaled(statement):
    """Provide one digit before the decimal in E fields. Restore scale for F fields.

    Called only for output FORMAT statements, with continuations joined and
    Hollerith padding preserved. A scale on an E group goes before its repeat.
    """
    pos = 0
    result = []
    while match := EDIT.search(statement, pos):
        result.append(statement[pos : match.start()])
        if match[1]:
            pos = match.end() + int(match[1])
            if pos > len(statement):
                raise ValueError("truncated Hollerith literal")
            result.append(statement[match.start() : pos])
        else:
            result.append(f"1P,{match[0]},0P")
            pos = match.end()
    return "".join(result) + statement[pos:]


def wrap(statement):
    return [statement[:72]] + [
        "     &" + statement[j : j + 66] for j in range(72, len(statement), 66)
    ]


def display(name, lines):
    """Do not scale any numeric reads. In particular MA798 and SN152 stay at 0P."""
    protected = {"136"} if name == "nec" else {"15"}
    out = []
    i = 0
    while i < len(lines):
        start = lines[i]
        if start[6:].lstrip().startswith("FORMAT") and start[:5].strip() not in protected:
            j = i + 1
            while (
                j < len(lines) and len(lines[j]) > 5 and lines[j][0] != "C" and lines[j][5] != " "
            ):
                j += 1
            joined = start[:6] + "".join(row[6:].ljust(66) for row in lines[i:j]).rstrip()
            converted = scaled(joined)
            out.extend(wrap(converted) if joined != converted else lines[i:j])
            i = j
        elif "DATA IFORM/" in start:
            # PRNT constructs a variable format. The remaining fields are only A/X.
            joined = start.replace("6HE13.4,", "8H1PE13.4,") + lines[i + 1][6:]
            out.extend(wrap(joined))
            i += 2
        else:
            out.append(start)
            i += 1
    return out


def native(name, source):
    """Keep the original row numbers through the changes to fixed-form records."""
    if sha(source) != SOURCES[name]:
        raise ValueError(f"unverified transcription of {name}")
    a = [""] + source.decode("ascii").splitlines()
    if name == "nec":
        changes = {
            1: "      PROGRAM NEC",
            2: "C",
            968: "C",
            975: a[975] + a[963][a[963].index("(") :],
            979: a[979].replace("NUNIT)", "NUNIT,END=3)"),
            980: "C",
            2536: a[2536] + "(X)",
            6337: "      CHARACTER*10 IA(*)",
            6338: a[6338].replace(" IA(1),", ""),
            LABEL: "8" + a[LABEL][1:],
            **{k: "C" for k in range(2869, 2876)},
            **{k: label_argument(a[k]) for k in PRNT},
        }
        entry = 64
    else:
        changes = {1: "      PROGRAM SOMNEC"}
        entry = 25
    for k, line in changes.items():
        a[k] = line
    a = [s.replace("CALL SECOND", "CALL CPU_TIME") for s in a]
    a.insert(entry, "      OPEN(UNIT=5,BLANK='ZERO')")
    return a[1:]


def generate(sources):
    """Return all host profiles. SOMNEC shares the TEST routine from NEC."""
    test = sources["nec"].decode("ascii").splitlines()[TEST]
    for name in ("nec", "somnec"):
        cards = native(name, sources[name])
        variants = {name + "-gnu": cards, name: display(name, cards)}
        if name == "nec":
            core = [
                row.replace("4000", "90000") if "IRESRV=4000" in row or "/CMB/" in row else row
                for row in variants[name]
            ]
            # The four edits must be the only differences. Use the original
            # indices before the new OPEN statement and display reflow.
            original = sources[name].decode("ascii").splitlines()
            if (
                tuple(
                    i
                    for i, r in enumerate(original, 1)
                    if "4000" in r and ("IRESRV=" in r or "/CMB/" in r)
                )
                != CAPACITY
            ):
                raise ValueError("matrix capacity declarations changed")
            if sum(x != y for x, y in zip(core, variants[name], strict=True)) != len(CAPACITY):
                raise ValueError("incomplete capacity control")
            variants["nec-in-core"] = core
        for program, lines in variants.items():
            if name == "somnec":
                lines = lines + test
            if any(len(s) > 72 for s in lines):
                raise ValueError(f"host edit exceeds column 72 for {program}")
            yield program, ("\n".join(lines) + "\n").encode("ascii")
