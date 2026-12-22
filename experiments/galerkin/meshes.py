"""Fixed physical intervals, independent changes to the cuts and the frequency."""

from dataclasses import dataclass, replace

from compatibility.validation.ladder import doublet
from compatibility.validation.mesh.drive import drives
from antsolve import Model, Wire

F0 = 299_792_458
FREQUENCIES = (275_000_000, 285_000_000, F0, 525_000_000, 550_000_000, 575_000_000, 600_000_000)
WIDTH = 0.5 / 21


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


def dipole(n=24, parts=3, *, hz=F0, move="uniform"):
    if move not in {"uniform", "drive", "tip"}:
        raise ValueError("unknown dipole move")
    a, b = (0, 0, -WIDTH / 2), (0, 0, WIDTH / 2)
    lower = Wire(1, n, (0, 0, -0.25), a, 0.001)
    upper = Wire(3, n, b, (0, 0, 0.25), 0.001)
    wires = (
        *_shift(lower, move == "tip", move == "drive"),
        Wire(2, parts, a, b, 0.001),
        *_shift(upper, move == "drive", move == "tip"),
    )
    sources = tuple((2, i + 1, 1 / parts) for i in range(parts))
    return Sample("dipole", n, move, Model(wires, sources, hz / 1e6))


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


def cases():
    for hz in FREQUENCIES:
        for n in (24, 32, 37, 64):
            yield dipole(n, hz=hz)
        for move in ("drive", "tip"):
            yield dipole(hz=hz, move=move)
        for n, p in ((64, 6), (128, 12)):
            yield dipole(n, p, hz=hz)
    for n in (8, 10, 16, 48, 80, 96, 128):
        yield dipole(n)
    for n in (24, 64):
        for p in (1, 2, 4, 6, 8, 12, 16, 24, 32):
            if (n, p) != (64, 6):
                yield dipole(n, p)
    for name in ("half", "bend", "parallel_lines", "doublet"):
        for k, drive, model in drives(name):
            if drive != "narrow":
                yield Sample(name, k, "uniform", model)
    for spacing in (0.05, 0.1):
        for factor in (1, 2, 4, 8):
            for move in ("uniform", "shack", "arms", "both"):
                yield feeder(factor, move, spacing=spacing)


def _quadratic(wire, start):
    n = wire.n
    a, b = wire.a[2], wire.b[2]
    cuts = [a]
    for i in range(1, n):
        t = i / n
        u = t**2 if start else 1 - (1 - t) ** 2
        cuts.append(a + (b - a) * u)
    cuts.append(b)
    for z0, z1 in zip(cuts[:-1], cuts[1:], strict=True):
        yield replace(wire, n=1, a=(0, 0, z0), b=(0, 0, z1))


def _graded_model(n, p, hz, move):
    base = dipole(n, p, hz=hz).model
    if move == "uniform":
        return base
    if move not in ("tips", "drive"):
        raise ValueError("unknown quadratic distribution")
    lower, drive, upper = base.wires
    wires = (*_quadratic(lower, move == "tips"), drive, *_quadratic(upper, move == "drive"))
    return replace(base, wires=wires)


def _parallel(model):
    # Rotate the dipole from +z to +x, add a passive wire and keep both meshes aligned.
    wires = tuple(
        replace(w, tag=w.tag + 3 * side, a=(w.a[2], 0, 0.01 * side), b=(w.b[2], 0, 0.01 * side))
        for side in (0, 1)
        for w in model.wires
    )
    return replace(model, wires=wires)


def graded():
    """Supplementary tube and matched linear tests, preserving the drive and count."""
    for hz in FREQUENCIES:
        for n, p in ((24, 3), (37, 3), (64, 3), (64, 6), (128, 12)):
            for move in ("tips", "drive"):
                yield Sample("graded", n, move, _graded_model(n, p, hz, move))
    for n, p in ((10, 1), (20, 2), (40, 4), (64, 6), (96, 9), (128, 12)):
        for move in ("uniform", "tips", "drive"):
            model = _parallel(_graded_model(n, p, F0, move))
            yield Sample("pair", n, move, model)
