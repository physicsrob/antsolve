"""Challenge deck state transitions and compare shared solves to fresh solves.

The draws exercise grouping and scheduling. Only the physical measurements
of already resolved actions are compared, using each method as its own control.
"""

from collections import Counter
from dataclasses import replace
import json
import random
import warnings

import antsolve
from ..replay import _independent

PREFIX = "CE\nGW 1 5 -.23 0 .4 .23 0 .4 .001\nGE\nFR 0 1 0 0 300\n"
CARDS = {
    "E": "EX 0 1 3 0 1",
    "e": "EX 0 1 2 0 .8 .01",
    "q": "EX 5 1 3 0 1",
    "i": "EX 1 2 1 0 30 0 0 15 0",
    "I": "EX 0 1 3 1 1",
    "s": "PT 2 1 3 3",
    "p": "PT -1",
    "m": "PT 0 1 2 2",
    "F": "FR 0 2 0 0 280 20",
    "f": "FR 0 1 0 0 280",
    "L": "LD 4 1 2 2 2 1",
    "l": "LD -1",
    "D": "LD 5 1 1 5 5.8e7",
    "g": "GN 1",
    "G": "GN -1",
    "T": "TL 1 2 1 4 50 .21",
    "t": "NT 0 -1",
    "N": "NT 1 2 1 4 .01 .02 .01 .01 .01 .02",
    "X": "XQ",
    "x": "XQ 1",
    "R": "RP 0 1 1 1000 60 0",
    "n": "NE 0 1 1 1 .31 .1 .1",
    "h": "NH 0 1 1 1 .31 .1 .1",
    "w": "WG",
    "k": "KH 0 0 0 0 .15",
    "K": "EK",
    "c": "CP 1 2 1 3",
    "C": "CP",
    "P": "PL 1 0 0 0",
}


def deck(key):
    return PREFIX + "".join(CARDS[s] + "\n" for s in key) + "EN\n"


def samples(count):
    rng = random.Random(1432)
    scripts = (
        "EX",
        "Ex",
        "ER",
        "En",
        "EXw",
        "EXn",
        "Ew",
        "FE",
        "FEn",
        "ix",
        "isX",
        "cEX",
        "ETX",
        "Ekx",
        "FI",
        "FgE",
        "FiR",
        "EXf",
        "qX",
        "ELX",
        "w",
        "ENx",
        "iPX",
        "eP",
        "E",
        "i",
    )
    for _ in range(count):
        yield rng.choice(scripts) + "".join(
            rng.choices(list(CARDS), k=rng.randint(1, 6))
        ) + rng.choice("XXxRnwh")


def validate(program):
    operator = source = None
    pending = 0
    for a in program.executions:
        key = (a.job, replace(a.model, sources=()), a.kh, a.kh_explicit, a.ek_explicit)
        if a.matrix_setup:
            operator, source = key, None
        elif key != operator:
            raise AssertionError("operator changed during reuse")
        if a.writes_green:
            continue
        drive = (a.model.sources, a.networks, a.incident, a.source_kind)
        if a.new_solution:
            source = drive
        elif drive != source:
            raise AssertionError("excitation changed during reuse")
        if a.receiving_segment or a.impedance_reference is not None:
            if a.receiving_segment and a.incident is None:
                raise AssertionError("missing incident wave")
            pending = (pending + 1) % a.group_size
    if pending:
        raise AssertionError("incomplete summary")


def exercise(solver, text, counts):
    run = solver.simulate(text)
    # Ensure the lazy report and all artifacts are actually produced.
    if not run.listing or any(not isinstance(v, bytes) for v in run.artifacts.values()):
        raise AssertionError("incomplete output")
    counts["actions"] += len(run.actions)
    for result in run.results:
        if not result.execution.matrix_setup:
            _independent(solver, run.program, result)
            counts["compared"] += 1
    counts["programs"] += 1


def main():
    parse = Counter()
    solvers = (antsolve.DefaultSolver(), antsolve.NEC2())
    runs = {method.name: Counter() for method in solvers}
    seen = set()
    for index, key in enumerate(samples(32000)):
        text = deck(key)
        try:
            program = antsolve.parse_program(text)
        except antsolve.DeckError:
            parse["rejected"] += 1
            continue
        validate(program)
        parse["accepted"] += 1
        if index >= 950 or key in seen:
            continue
        seen.add(key)
        for method in solvers:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", antsolve.AccuracyWarning)
                try:
                    exercise(method, text, runs[method.name])
                except Exception as exc:
                    raise AssertionError(f"{method.name} failed on {key}\n{text}") from exc
    print(json.dumps(dict(draws=parse, solvers=runs), indent=2))


if __name__ == "__main__":
    main()
