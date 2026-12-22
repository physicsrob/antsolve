"""Select cuts, tune a loaded dipole and check both choices on one unused mesh.

Run `python -m experiments.solvers.study`. The NEC-2 mesh warning is expected.
A missed target stays visible while the independent evaluation still runs.
"""

from dataclasses import replace
import json

import torch

from experiments.design.problems import PROBLEMS
from experiments.design.search import search
from experiments.meshing import optimize_mesh
from antsolve.design import mesh_for
from antsolve.design.diagnostics import power_balance

from . import Galerkin, NEC2, SeriesLoad

DIPOLE = next(p for p in PROBLEMS if p.name == "dipole")
RESISTANCE = 7.5


def _loads(source):
    return (SeriesLoad(source.minus, source.plus, resistance_ohm=RESISTANCE),)


def _loaded_problem(method):
    def solve(wires, source, **options):
        # Each geometry evaluation owns fresh Points. Attach the resistor to
        # the new voltage span, preserving tensor-valued dimensions.
        return method.solve(wires, source, loads=_loads(source), **options)

    return replace(DIPOLE, solve=solve)


def tune(method):
    wires, source = DIPOLE.layout(*DIPOLE.start)
    seed = mesh_for(wires, source, counts={"lower": (4,), "upper": (4,)})
    f = DIPOLE.frequency_hz
    study = optimize_mesh(
        wires,
        source,
        mesh=seed,
        solve=method.solve,
        loads=_loads(source),
        frequency_hz=(f - 10e6, f, f + 10e6),
        directions=((0, 0), (45, 30)),
        stability=0.025,
        max_solves=10,
        max_segments=72,
    )
    case = _loaded_problem(method)

    def score(x):
        value, result = case.evaluate(x, study.mesh)
        if result.solver != method.name or result.mesh is not study.mesh:
            raise AssertionError("method or cuts changed during the search")
        return value

    trials, best = search(score, case.start, case.lower, case.upper)
    return dict(
        solver=method.name,
        segments=study.mesh.segment_count,
        solves=len(study.trials),
        stop=study.stop,
        met=study.met,
        worst=study.selected.worst,
        length_m=trials[best].x[0],
        step=best,
        reflected_fraction=-trials[best].score,
    )


def _deck_impedance(method, length):
    # The three equal drives each supply one third of a volt. Their mean
    # current is work-conjugate to the total voltage. Add the physical
    # series resistor once, outside the unloaded antenna calculation.
    z = 0.25 / 21
    deck = f"""CE Unloaded split drive
GW 1 21 0 0 {-length/2:.17g} 0 0 {-z:.17g} .001
GW 2 23 0 0 {z:.17g} 0 0 {length/2:.17g} .001
GW 3 3 0 0 {-z:.17g} 0 0 {z:.17g} .001
GE
FR 0 1 0 0 299.792458
EX 0 3 1 0 .3333333333333333
EX 0 3 2 0 .3333333333333333
EX 0 3 3 0 .3333333333333333
XQ
EN
"""
    (result,) = method.simulate(deck).results
    return 3 / sum(port.current for port in result.solution.ports) + RESISTANCE


@torch.no_grad()
def check(method, choices):
    case = _loaded_problem(method)
    mesh = mesh_for(
        *case.layout(*case.start), counts={"lower": (21,), "upper": (23,)}, drive_parts=3
    )
    for name, length in choices.items():
        score, result = case.evaluate((length,), mesh)
        z = result.impedance_ohm.item()
        error = abs(z - _deck_impedance(method, length))
        if not error < 1e-7:
            raise ArithmeticError(f"design/deck discrepancy of {error:g} ohm")
        torch.testing.assert_close(
            result.load_loss_w,
            0.5 * RESISTANCE * result.feed_current_a.abs().square(),
            rtol=1e-10,
            atol=1e-15,
        )
        power = power_balance(result)
        yield dict(
            solver=method.name,
            choice=name,
            length_m=length,
            segments=mesh.segment_count,
            impedance_ohm=[z.real, z.imag],
            reflected_fraction=-score.item(),
            deck_error_ohm=error,
            residual_fraction=(power.residual_w / power.accepted_w).item(),
        )


def main():
    methods = (NEC2(), Galerkin())
    chosen = [tune(method) for method in methods]
    lengths = {"initial": DIPOLE.start[0], **{row["solver"]: row["length_m"] for row in chosen}}
    holdout = [row for method in methods for row in check(method, lengths)]
    print(json.dumps(dict(search=chosen, holdout=holdout), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
