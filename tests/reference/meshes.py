"""Fixed physical intervals, independent changes to the cuts and the frequency."""

from dataclasses import dataclass, replace

from antsolve import Model
from tests.fixtures.wires import doublet


@dataclass(frozen=True)
class Sample:
    case: str
    count: int  # per passive arm for dipole, graded and pair, subdivision factor otherwise
    move: str
    model: Model

    @property
    def frequency_hz(self):
        return round(self.model.f * 1e6)

    @property
    def parts(self):
        return len(self.model.sources)

    @property
    def key(self):
        return self.case, self.frequency_hz, self.count, self.parts, self.move

    @property
    def straight(self):
        return self.case in {"dipole", "half", "parallel_lines", "graded", "pair"}


def _shift(wire, start, end):
    """At either end, replace [1, 1] passive lengths by [0.5, 1.5]."""
    if not (start or end):
        yield wire
        return
    n = wire.n
    if n < 2 * (int(start) + int(end)):
        raise ValueError("too few passive segments")
    cuts = {}
    if start:
        cuts.update({0.5: 1, 2: 1})
    middle = n - 2 * (int(start) + int(end))
    if middle:
        cuts[n - 2 if end else n] = middle
    if end:
        cuts.update({n - 0.5: 1, n: 1})
    a = wire.a
    for i, length in cuts.items():
        b = (
            wire.b
            if i == n
            else tuple(x + (y - x) * (i / n) for x, y in zip(wire.a, wire.b, strict=True))
        )
        yield replace(wire, a=a, b=b, n=length)
        a = b


def feeder(factor, move="uniform", *, spacing=0.05):
    if move not in {"uniform", "shack", "arms", "both"}:
        raise ValueError("unknown doublet move")
    shack = move in {"shack", "both"}
    arms = move in {"arms", "both"}
    base = doublet(5 * factor, 7 * factor, spacing=spacing)
    wires = []
    for wire in base.wires[:4]:
        if wire.tag in (1, 2):
            wires.extend(_shift(wire, arms, False))
        else:
            wires.extend(_shift(wire, shack, arms))
    model = replace(base, wires=(*wires, base.wires[-1]))
    return Sample(f"feeder{round(spacing * 1000)}", factor, move, model)
