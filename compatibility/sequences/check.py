"""Check the interpreter and candidate listing against saved NEC2DX order traces."""

import argparse
from collections import Counter
from itertools import zip_longest
import json

from ..program import Unsupported, parse_program
from ..writer import records
from . import GEOMETRY
from .reference import evidence
from .trace import trace

REFERENCE_ONLY = {"near_with_kernel": "NE", "near_over_ground": "NH"}


def _same(expected, actual, label):
    for i, (want, got) in enumerate(zip_longest(expected, actual), 1):
        if want != got:
            raise ValueError(f"{label} event {i} expected {want}, got {got}")


def _schedule(events):
    """Attach the last frequency even to triggers that print no new header."""
    mhz = None
    for serial, kind, *args in events:
        if kind == "frequency":
            mhz = args[0]
        if kind in ("frequency", "matrix", "feed", "NE", "NH", "RP"):
            yield serial, kind, mhz


def _planned(program):
    for execution in program.executions:
        card = execution.trigger.line - len(GEOMETRY)
        mhz = execution.model.f
        if execution.frequency_header:
            yield card, "frequency", mhz
        if execution.matrix_setup:
            yield card, "matrix", mhz
        if execution.new_solution:
            yield card, "feed", mhz
        elif not execution.requests:
            raise ValueError(f"empty action on card {card}")
        for request in execution.requests:
            yield card, request.kind, mhz


def compare(probe, reference, backend="numpy"):
    """Raise on structural differences. Keep printed wavelengths as a diagnostic."""
    try:
        program = parse_program(probe.deck, "free")
    except Unsupported as error:
        if REFERENCE_ONLY.get(probe.name) != error.code:
            raise
        return {"status": "unsupported", "reason": str(error)}
    _same(_schedule(reference["events"]), _planned(program), "interpreter")
    actual = trace(probe, "\n".join(records(program, backend)) + "\n")
    _same(reference["events"], actual["events"], "listing")
    if actual["layout_sha256"] != reference["layout_sha256"]:
        raise ValueError("different normalized listing layout")
    waves = zip(reference["wavelengths_m"], actual["wavelengths_m"], strict=True)
    return {"status": "matched", "wavelength_differences": sum(a != b for a, b in waves)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--backend", choices=("numpy", "torch"), default="numpy")
    args = parser.parse_args()
    counts = Counter()
    for p, row in evidence():
        try:
            result = compare(p, row, args.backend)
        except (ValueError, ArithmeticError, RuntimeError, AssertionError) as exc:
            result = {"status": "failed", "reason": str(exc)}
        if result["status"] != "matched":
            print(json.dumps({"name": p.name, **result}))
        counts[result["status"]] += 1
        if result["status"] == "matched":
            counts["wavelength_headers"] += len(row["wavelengths_m"])
            counts["wavelength_differences"] += result["wavelength_differences"]
    print(json.dumps(dict(backend=args.backend, **counts), sort_keys=True))
    if counts["failed"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
