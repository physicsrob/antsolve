"""Fixed free-space controls for the mesh study. No solver or deck changes."""

from pathlib import Path

from antsolve import parse_program

from ..ladder import doublet

HERE = Path(__file__).resolve().parent
DECKS = HERE.parents[2] / "benchmarks" / "models"
NAMES = ("half", "bend", "parallel_lines", "doublet", "yagi")


def cases():
    """Five existing 1 V, single-source, unloaded thin-wire problems."""
    models = {}
    for name in NAMES:
        if name == "doublet":
            models[name] = doublet(10, 14)
        else:
            deck = (DECKS / f"{name}.nec").read_bytes()
            (job,) = parse_program(deck, dialect="free").executions
            models[name] = job.model
    return models


def groups(name):
    """Eligible bisections. Each entry is a tuple of (tag, one-based local index).

    Within an antenna each choice adds the same number of unknowns. Preserve
    reflection or rotation symmetry, parallel alignment and the whole EX span.
    The unmatched centers of the two passive Yagi wires stay fixed as well.
    """
    if name == "half":
        return tuple(((1, i), (1, 22 - i)) for i in range(1, 11))
    if name == "bend":
        return tuple(((t, i),) for t in (1, 2) for i in range(1, 11) if (t, i) != (1, 10))
    if name == "parallel_lines":
        return tuple(((1, i), (1, 22 - i), (2, i), (2, 22 - i)) for i in range(1, 11))
    if name == "doublet":
        arms = tuple(((1, i), (2, i)) for i in range(1, 11))
        line = tuple(((3, i), (4, i)) for i in range(1, 15))
        return arms + line
    if name == "yagi":
        return tuple(((t, i), (t, 22 - i)) for t in (1, 2, 3) for i in range(1, 11))
    raise KeyError(name)
