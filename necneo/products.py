"""Materialize NEC output files from an action stream, independently of the listing.

The caller supplies a function that opens a fresh binary destination for
a named output. It owns all destinations, including cleanup on failure.
"""

from collections.abc import Callable, Iterable, Iterator
from io import BytesIO
from itertools import groupby
from typing import BinaryIO

from . import plots
from .ngf import filename
from .requests import Program
from .results import Action, GreenResult, Result, checked_actions

OpenFile = Callable[[str], BinaryIO]


def _write(stream, records):
    for row in records:
        stream.write((row + "\n").encode("ascii"))


def _plot_stream(program, actions, create):
    """Unit 8 stays open across jobs. PL switches the target only once."""
    groups = groupby(actions, lambda a: a.execution.trigger.line)
    line, group = next(groups, (None, ()))
    structures = iter(program.structures)
    flags = (0, 0, 0, 0)
    stream = None
    opened = False
    for card in program.cards:
        if card.code == "GE":
            model = next(structures)
            # DATAGN writes geometry before MAIN clears the old flags.
            if (card.ints[1] or flags[0] == 1) and model.n:
                if stream is None:
                    stream = create("fort.8")
                _write(stream, plots.geometry(model))
            flags = (0, 0, 0, 0)
        elif card.code == "PL":
            flags = card.ints
            if not opened:
                stream = create("PLTDAT.NEC")
                opened = True
        if card.line == line:
            for action in group:
                if flags[0] and isinstance(action, Result):
                    _write(stream, plots.records(action, flags))
                yield action
            line, group = next(groups, (None, ()))
    if line is not None:
        raise ValueError("plot results do not match the input program")


def _products(program, actions, create, save):
    """Stream plot rows. Only the last WG supplies a complete binary file."""
    actions = checked_actions(program, actions)
    if program.dialect == "free" and any(
        c.code == "PL" or (c.code == "GE" and c.ints[1]) for c in program.cards
    ):
        actions = _plot_stream(program, actions, create)
    saved = None
    for action in actions:
        if isinstance(action, GreenResult):
            saved = action.file
        yield action
    if saved is not None:
        save(filename(program.dialect), saved.to_bytes())


def with_artifacts(
    program: Program, actions: Iterable[Action], create: OpenFile
) -> Iterator[Action]:
    """Forward each action once and write the requested binary destinations."""

    def save(name, data):
        create(name).write(data)

    yield from _products(program, actions, create, save)


def collect(program: Program, actions: Iterable[Action]) -> dict[str, bytes]:
    """In-memory destinations for the Python API."""
    streams: dict[str, BytesIO] = {}
    saved: dict[str, bytes] = {}

    def create(name):
        streams[name] = BytesIO()
        return streams[name]

    # The WG payload is already immutable bytes. Keep a shared reference
    # so a cached file map never doubles the dense factors in a pickled Run.
    for _ in _products(program, actions, create, saved.__setitem__):
        pass
    return {name: stream.getvalue() for name, stream in streams.items()} | saved
