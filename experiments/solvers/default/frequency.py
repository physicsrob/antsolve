"""Separate card-order control for the public examples with a trailing sweep."""

from argparse import ArgumentParser
from hashlib import sha256
from pathlib import Path

import antsolve

from experiments.solvers.validation.controls import write
from . import programs


def move(program):
    """Move the single trailing FR after GE and request the first frequency only."""
    cards = [c for c in program.cards if c.code == "FR"]
    if not cards or not program.executions or cards[-1].line <= program.executions[-1].trigger.line:
        return None
    (card,) = cards
    (geometry,) = (c.line for c in program.cards if c.code == "GE")
    lines = program.source.splitlines()
    del lines[card.line - 1]
    lines.insert(geometry, f"FR 0 1 0 0 {card.reals[0]}".encode("ascii"))
    adjusted = antsolve.parse_program(b"\n".join(lines) + b"\n")
    programs.require(len(adjusted.executions) == len(program.executions), "action count changed")
    for old, new in zip(program.executions, adjusted.executions, strict=True):
        programs.require(
            old.model.wires == new.model.wires
            and old.trigger.code == new.trigger.code
            and new.model.f == card.reals[0],
            "unexpected geometry, trigger or frequency",
        )
    return adjusted


def cases(cache):
    for panel, identity, path, digest in programs.programs(cache):
        data = path.read_bytes()
        programs.require(sha256(data).hexdigest() == digest, "archive content changed")
        original = antsolve.parse_program(data)
        adjusted = move(original)
        if adjusted is None:
            continue
        item = programs.run(panel, identity, adjusted, power=True)
        programs.require(item[7] == "ok", "adjusted program failed")
        yield dict(
            id=identity,
            original_mhz=original.executions[0].model.f,
            first_mhz=adjusted.executions[0].model.f,
            actions=item[3],
            points=item[4],
            nonpositive=item[5],
            order=item[8],
            power_error=item[9],
            refined_error=item[10],
        )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--cache", required=True, type=Path)
    write(cases(parser.parse_args().cache))
