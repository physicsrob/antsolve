"""Small EK/KH controls separating matrix, current and observation effects."""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np

from compatibility.contracts.probes import record
from compatibility.sequences import probes
from necneo import wire_plan
from necneo.compat import simulate
from necneo.kernels import fields

MODELS = Path(__file__).resolve().parents[2] / "benchmarks/models"
KH = "KH 0 0 0 0 5"
CASES = (("close", "EK"), ("far", KH), ("single", KH), ("far", "EK\n" + KH))


def deck(case, control="", *, load=False, split=1, fixed=False):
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
    lines = [w.replace(f" {n} ", f" {split*n} ", 1) for w in wires]
    lines += ["GE 0", "FR 0 1 0 0 299.8"]
    center = n // 2 + 1
    if load:
        lines.append(f"LD 0 1 {center} {center} 12 5.E-09 0")
    lines += control.splitlines()
    for j in range(split):
        lines.append(f"EX 0 1 {(center-1)*split+j+1} 0 {1/split:.17g}")
    for key in ("NE", "NH"):
        lines.append(f"{key} 0 3 1 1 .003 .003 .003 .6 0 0")

    def write(line):
        row = record(line, fixed)
        # The printed 1981 reader uses an I3 geometry tag. The probe utility
        # otherwise supplies the later Sun-4 reader's I4 geometry width.
        return row[:2] + row[3:] if fixed and row[:2] in ("GW", "GE") else row

    return "CE\n" + "".join(write(line) + "\n" for line in lines) + "EN\n"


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


def activity():
    """Replace one setting by its default, preserving declaration groups and restarts."""
    for name, line, default in (("EK", "EK", "EK -1"), ("KH", KH, "KH 0 0 0 0 1")):
        decks = actions = changed = 0
        for probe in probes():
            if line not in probe.controls:
                continue
            a = simulate(probe.deck)
            b = simulate(probe.deck.replace((line + "\n").encode(), (default + "\n").encode()))
            decks += 1
            for x, y in zip(a.results, b.results, strict=True):
                event = x.execution
                if not (event.model.ek if name == "EK" else event.kh != 1):
                    continue
                actions += 1
                difference = np.max(abs(x.solution.currents - y.solution.currents))
                for p, q in zip(x.observations, y.observations, strict=True):
                    difference = max(difference, np.max(abs(p.values - q.values)))
                if difference > 1e-12:
                    changed += 1
        print(f"{name}: {decks} programs, {actions} active actions, {changed} changed")


def native_inputs(fixed):
    return {
        (case, setting, load): deck(case, setting, load=load, fixed=fixed).encode("ascii")
        for case, choice in CASES
        for setting in ("", choice)
        for load in (False, True)
    }


def check_native():
    """Only run the bounded, pinned cards above on the authenticated builds."""
    from hashlib import sha256

    from compatibility.acceptance import compare
    from compatibility.fortran import driver
    from tests.native import readers

    expected = {
        "free": "6f92222c388393444de6d4789c4df4ee244bfcb8856e81ce6adc7225560b5f43",
        "fixed-bz": "d95660c1cd38aa99383b2690cffe723e0d46a760058cfef1942fa592f1dd0d11",
    }
    failures = []
    for dialect, reference in readers():
        inputs = native_inputs(dialect == "fixed-bz")
        if sha256(b"".join(inputs.values())).hexdigest() != expected[dialect]:
            raise driver.Guarded("review EK and KH inputs before native replay")
        count = 0
        for key, text in inputs.items():
            report = reference(text)
            result = compare(report, simulate(text, dialect=dialect).listing, deck=text)
            if result.passed:
                count += 1
            else:
                failures.append((dialect, key, result.note))
        print(f"{dialect}: {count}/{len(inputs)} historical listing comparisons passed")
    if failures:
        raise AssertionError(failures)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true", help="also check local Fortran listings")
    args = parser.parse_args()
    activity()
    print("case control LD | relative matrix, dZ, dE, dH, fixed-current dE, fixed-current dH")
    for case, choice in CASES:
        for load in (False, True):
            values = effect(case, choice, load)
            label = "+".join(line[:2] for line in choice.splitlines())
            print(case, label, int(load), *(f"{v:.8g}" for v in values))
    if args.native:
        check_native()
