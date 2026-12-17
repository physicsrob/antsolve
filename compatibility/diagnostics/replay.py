"""Bounded paired controls for card capacity checks and tagged LD vs EX lookup."""

import argparse
import json
from pathlib import Path
import re

from compatibility.changes.replay import binaries
from compatibility.contracts.probes import DIPOLE, DIRECTOR, EX, GEOMETRY, record, DIAGNOSTICS
from compatibility.fortran import driver
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from compatibility.lineage.cards import fixed_records
from compatibility.lineage.replay import write_tsv
from compatibility.models import corpus, observations
from compatibility.printed.replay import verify_build
from experiments.check_reports import input_rows

from . import HERE

LOAD = "LD 4 1 4 4 10"
ZERO = "LD 4 1 4 4 0"
DISC = "EX 5 1 4 0 1"
MIXED = ["NT 1 3 2 3 0.01 0 -0.01 0 0.01 0", "TL 1 3 2 3 50 0.3"]
MESSAGES = {k: DIAGNOSTICS[k] for k in ("26", "27", "28")}
MESSAGES.update(
    {
        str(i): "NUMBER OF " + kind + " CARDS EXCEEDS STORAGE ALLOTTED"
        for i, kind in enumerate(("EXCITATION", "LOADING", "NETWORK"), 29)
    }
)


def controls():
    # MAIN checks these counts before storing the next entry. None of
    # these groups reaches a matrix operation or a network port table.
    yield "full", [EX] * 30 + [DISC] * 30 + [LOAD] * 30 + MIXED * 15
    yield "ex31", [EX] * 31
    yield "disc31", [DISC] * 31
    yield "load31", [LOAD] * 31
    yield "mixed31", MIXED * 15 + [MIXED[1]]
    # Two seven-segment tags. 8 is outside tag 1. No absolute selectors.
    yield "bare", [EX, "XQ"]
    yield "ex8", ["EX 0 1 8 0 1"]
    yield "load8", ["LD 4 1 8 8 10", EX, "XQ"]
    yield "absent", ["LD 4 3 4 4 10", EX, "XQ"]
    yield "zero_first", [ZERO, LOAD, EX, "XQ"]
    yield "zero_last", [LOAD, ZERO, EX, "XQ"]


def decks():
    for name, cards in controls():
        if len(cards) > 4:
            if len(cards) > 120 or set(cards) - {EX, DISC, LOAD, *MIXED}:
                raise ValueError("capacity cases must end without execution")
        if "XQ" in cards and (
            cards[-2:] != [EX, "XQ"]
            or len(cards) > 4
            or any(not line.startswith("LD 4 ") for line in cards[:-2])
        ):
            raise ValueError("unexpected numerical request")
        rows = [DIPOLE, DIRECTOR, "GE", *cards, "EN"]
        data = ["CE Diagnostic control"]
        for row in rows:
            s = record(row, True)
            if row[:2] in GEOMETRY:
                s = s[:2] + s[3:]
            data.append(s)
        deck = ("\n".join(data) + "\n").encode("ascii")
        if corpus.fingerprint(fixed_records(deck)) != corpus.fingerprint(
            corpus.records("\n".join(rows).encode())
        ):
            raise ValueError("I3 mismatch")
        yield name, deck


def read(text, deck):
    codes = [r[0] for r in fixed_records(deck)][3:]
    echoes = [
        (int(n), key) for n, key in re.findall(r"(?m)^ \*{5} DATA CARD NO\. *(\d+)   (\w\w)", text)
    ]
    hits = [k for k, s in MESSAGES.items() if s in text]
    (number,) = hits or ["-"]
    stopped = number not in ("-", "28")
    if stopped:
        if (
            observations.EN.search(text)
            or "RUN TIME =" in text
            or MESSAGES[number] not in text.strip().splitlines()[-1]
        ):
            raise ValueError("unexpected stop")
        codes = codes[:-1]
    elif observations.shape(text, 1) != "14/0":
        raise ValueError("incomplete geometry")
    if echoes != list(enumerate(codes, 1)):
        raise ValueError("missing card echo")
    feeds = list(input_rows(text))
    solved = "XQ" in codes and not stopped
    if len(feeds) != solved or text.count("FILL=") != solved:
        raise ValueError("unexpected numerical work")
    z = feeds[0][4] if solved else None
    if solved and feeds[0][:3] != (1, 4, 1):
        raise ValueError("unexpected feed")
    currents = "-"
    if solved:
        raw = text.split("CURRENTS AND LOCATION")[1].split("POWER BUDGET")[0]
        if len(re.findall(r"(?m)^ +[0-9]+ ", raw)) != 14:
            raise ValueError("missing current rows")
        currents = sha(raw.encode())
    return dict(
        current_sha256=currents,
        diagnostic=number,
        outcome="stop" if stopped else "solved" if solved else "parsed",
        echoes=len(echoes),
        listed_loads=text.count("FIXED IMPEDANCE"),
        R_ohm=z.real if solved else "-",
        X_ohm=z.imag if solved else "-",
    )


def replay(printed, control, output, check):
    verify_build(printed)
    programs = binaries(printed, control)
    inputs = list(decks())
    output.mkdir(parents=True)
    (output / "programs.json").write_text(
        json.dumps({p.name: digest(p) for p in programs}, indent=2) + "\n"
    )
    rows = []
    for name, deck in inputs:
        for p in programs:
            folder = output / "runs" / name / p.name
            folder.mkdir(parents=True)
            (folder / "case.nec").write_bytes(deck)
            old = p.name == "nec"
            driver.invoke(p, deck if old else driver.INPUT, folder, timeout=5)
            if (folder / (p.name + ".stderr")).read_bytes():
                raise ValueError("unexpected stderr")
            text = (folder / ("nec.stdout" if old else "case.out")).read_text(encoding="ascii")
            rows.append(
                dict(
                    case=name,
                    program=p.name,
                    status=int((folder / (p.name + ".status")).read_text()),
                    **read(text, deck),
                    input_sha256=sha(deck),
                    listing_sha256=listing_hash(text)
                )
            )
    path = output / "controls.tsv"
    write_tsv(path, rows)
    if check and digest(path) != digest(HERE / path.name):
        raise ValueError("control observations changed")
    print(len(rows), "control runs")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("printed", "control", "output"):
        parser.add_argument("--" + k, required=True, type=Path)
    parser.add_argument("--check", action="store_true")
    replay(**vars(parser.parse_args()))


if __name__ == "__main__":
    main()
