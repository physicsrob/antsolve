"""Repartition only the five fixtures. These spans are independent of the user deck."""

from dataclasses import replace
from functools import cache
from itertools import groupby

from .fixtures import cases, groups


@cache
def _originals():
    return cases()


def _split(wire, counts):
    """Coalesce adjacent equal-length pieces, sharing the original end coordinates."""
    start = wire.a
    last = 0
    for factor, run in groupby(counts):
        length = len(list(run))
        last += length
        end = (
            wire.b
            if last == wire.n
            else tuple(a + (b - a) * (last / wire.n) for a, b in zip(wire.a, wire.b, strict=True))
        )
        yield replace(wire, n=length * factor, a=start, b=end)
        start = end


def refined(name, factor=2, selected=None):
    """Split original segments in the chosen one-based groups or across the antenna.

    With no selection split all except the source and its matched parallel
    neighbor. This also subdivides the centers of the passive Yagi elements.
    """
    if type(factor) is not int or factor < 1:
        raise ValueError("expected a positive integer subdivision")
    model = _originals()[name]
    ((drive, local, voltage),) = model.sources
    locked = {(drive, local)}
    if name == "parallel_lines":
        locked.add((2, local))
    if selected is not None:
        choices = groups(name)
        ids = tuple(selected)
        if any(type(i) is not int or not 1 <= i <= len(choices) for i in ids):
            raise ValueError("group outside the fixture")
        if len(set(ids)) != len(ids):
            raise ValueError("duplicate group")
        selected = {key for i in ids for key in choices[i - 1]}
        if selected & locked:
            raise ValueError("cannot split a locked span")

    wires = []
    for wire in model.wires:
        counts = []
        for i in range(1, wire.n + 1):
            key = wire.tag, i
            split = key not in locked if selected is None else key in selected
            counts.append(factor if split else 1)
        if wire.tag == drive:
            source = (drive, sum(counts[: local - 1]) + 1, voltage)
        wires.extend(_split(wire, counts))
    return replace(model, wires=tuple(wires), sources=(source,))
