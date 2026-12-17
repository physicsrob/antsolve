"""When does a nearly split dipole become one connected wire?

Two equal arms, optionally different segmentation and record order. The
hypothesis uses Manhattan distance for the gap and the physical length of
each segment for its own threshold. No inference about the exact equality tie.
"""

import csv
from collections import Counter
from dataclasses import replace

import numpy as np

from ..tensor.wire import Plan
from .engine import normrel, run
from .models import RESULTS, Model, Wire
from .probe import Probe


def create(axis, gap_um, n2, reverse):
    u = np.asarray(axis) / np.linalg.norm(axis)
    gap = u * gap_um * 1e-6
    wires = (
        Wire(1, 10, tuple(-0.25 * u), (0.0, 0.0, 0.0), 1e-5),
        Wire(2, n2, tuple(gap), tuple(gap + 0.25 * u), 1e-5),
    )
    return Model(wires[::-1] if reverse else wires, ((1, 10, 1.0),))


def predict(m):
    """Three-way hypothesis for this two-ended test, with no ties."""
    lower, upper = sorted(m.wires, key=lambda w: w.tag)
    delta = np.abs(np.subtract(upper.a, lower.b)).sum()
    matches = sum(delta < 1e-3 * np.linalg.norm(np.subtract(w.a, w.b)) / w.n for w in m.wires)
    return ("open", "ambiguous", "joined")[matches]


def resolved(m):
    """Split GW into its individual segments. Move only the two tips."""
    status = predict(m)
    if status == "ambiguous":
        raise ValueError("Only one end considers the other connected")
    if status == "open":
        return m
    lower, upper = sorted(m.wires, key=lambda w: w.tag)
    contact = (np.array(lower.b) + np.array(upper.a)) / 2
    elements = []
    for w in m.wires:
        ends = np.linspace(w.a, w.b, w.n + 1)
        ends[-1 if w.tag == 1 else 0] = contact
        elements.extend(
            Wire(w.tag, 1, tuple(a), tuple(b), w.radius)
            for a, b in zip(ends[:-1], ends[1:], strict=True)
        )
    return replace(m, wires=tuple(elements))


def solve(m):
    p = Plan(m)
    matrix, _, _, (a, _, c) = p.solve()
    current = a + c
    return matrix, current, 1 / current[p.feeds[0]]


def sample():
    for axis in ((0, 0, 1), (1, 0, 1), (1, 1, 1)):
        for n2 in (10, 15):
            for reverse in (False, True):
                for gap in (
                    0.0,
                    5.0,
                    9.0,
                    10.0,
                    11.5,
                    12.0,
                    14.0,
                    14.5,
                    15.0,
                    16.5,
                    17.0,
                    17.5,
                    18.0,
                    20.0,
                    24.9,
                    25.1,
                    40.0,
                ):
                    yield axis, n2, reverse, gap, create(axis, gap, n2, reverse)


def study():
    probe = Probe()
    for axis, n, reverse, gap, m in sample():
        hypothesis = predict(m)
        record = dict(
            axis="".join(map(str, axis)),
            n2=n,
            reverse=reverse,
            gap_um=gap,
            hypothesis=hypothesis,
            outcome="",
            exception="",
            R="",
            X="",
            naive_rel="",
            tip_error_m="",
            matrix_rel="",
            current_rel="",
            port_rel="",
        )
        probe.start()
        try:
            ref, _ = run(probe.api, m, False)
        except (RuntimeError, SystemError) as exc:
            if "Unknown exception" not in str(exc):
                raise
            record.update(outcome="exception", exception=type(exc).__name__)
            yield record
            continue
        data = probe.arrays()
        geom = data["geometry"]
        left, right = (n + 9, 0) if reverse else (9, 10)
        same = (geom[9, left] == right + 1, geom[8, right] == left + 1)
        outcome = "joined" if all(same) else ("open" if not any(same) else "partial")
        zin = ref["impedance"][0]
        record.update(outcome=outcome, R=zin.real, X=zin.imag, naive_rel=abs(solve(m)[2] / zin - 1))
        if outcome == hypothesis:
            matrix, cur, port = solve(resolved(m))
            contact = np.array(next(w.a for w in m.wires if w.tag == 2))
            target = contact / 2 if outcome == "joined" else np.zeros(3)
            tip = data["wavelength"] * (geom[:3, left] + geom[3, left] * geom[5:8, left] / 2)
            record.update(
                matrix_rel=normrel(matrix, data["matrix"]),
                current_rel=normrel(cur, ref["currents"]),
                port_rel=abs(port / zin - 1),
                tip_error_m=np.linalg.norm(target - tip),
            )
        yield record


if __name__ == "__main__":
    rows = list(study())
    print(Counter((r["hypothesis"], r["outcome"]) for r in rows))
    for k in ["tip_error_m", "matrix_rel", "current_rel", "port_rel", "naive_rel"]:
        print(k, max(r[k] for r in rows if r[k] != ""))
    with (RESULTS / "junctions.csv").open("w") as f:
        writer = csv.DictWriter(f, rows[0])
        writer.writeheader()
        writer.writerows(rows)
