"""Small EK/KH controls separating matrix, current and observation effects."""

import numpy as np

from antsolve.compat import simulate, wire_plan
from antsolve.kernels import fields

from . import FIXTURES
from .cards import record

MODELS = FIXTURES / "free"
KH = "KH 0 0 0 0 5"
CASES = (("close", "EK"), ("far", KH), ("single", KH), ("far", "EK\n" + KH))


def deck(case, control="", *, load=False, split=1):
    """Fixed physical excitation, with optional explicit bisection for reference."""
    if case == "close":
        text = (MODELS / "parallel_lines.nec").read_text()
        wires = [line for line in text.splitlines() if line.startswith("GW")]
        n = 21
    elif case in ("single", "far"):
        wires = ["GW 1 7 0 0 -.25 0 0 .25 .001"]
        if case == "far":
            wires.append("GW 2 7 1.2 0 -.25 1.2 0 .25 .001")
        n = 7
    else:
        raise ValueError(case)
    if split not in (1, 2) or (load and split != 1):
        raise ValueError("only bisect unloaded reference decks")
    lines = [w.replace(f" {n} ", f" {split * n} ", 1) for w in wires]
    lines += ["GE 0", "FR 0 1 0 0 299.8"]
    center = n // 2 + 1
    if load:
        lines.append(f"LD 0 1 {center} {center} 12 5.E-09 0")
    lines += control.splitlines()
    for j in range(split):
        lines.append(f"EX 0 1 {(center - 1) * split + j + 1} 0 {1 / split:.17g}")
    for key in ("NE", "NH"):
        lines.append(f"{key} 0 3 1 1 .003 .003 .003 .6 0 0")

    return "CE\n" + "".join(record(line, False) + "\n" for line in lines) + "EN\n"


def effect(case, control, load=False):
    """Compare to default settings on the same antenna, frequency, drive and cuts."""
    a, b = [simulate(deck(case, c, load=load)) for c in ("", control)]
    p, q = [wire_plan(run.program, index=0) for run in (a, b)]
    g = p.geometry()
    m, _, _, abc = p.solve(g)
    n = q.assemble(g, q.basis(g))
    # Keep ordinary solved currents fixed. Change only the projector settings.
    points = a.results[0].observations[0].points.copy()
    e0, h0 = fields(g, abc, points, plan=p)
    e1, h1 = fields(g, abc, points, plan=q)
    delta = [
        np.max(abs(x.observations[0].values - y.observations[0].values))
        for x, y in zip(a.results, b.results, strict=True)
    ]
    return (
        (n - m).norm().item() / m.norm().item(),
        abs(a.results[0].impedances[0] - b.results[0].impedances[0]),
        *delta,
        np.max(abs(e1 - e0)),
        np.max(abs(h1 - h0)),
    )
