"""Check the new nearby-pair rules at the port and on the applicable deck corpus."""

from argparse import ArgumentParser
import csv
from functools import partial
import json
import sys

import torch

from necneo import Galerkin, parse_program
from necneo.design import PerfectGround
from necneo.solvers.problem import Conditions, Sampling, Wires

from .decks import _errors, programs
from .line_checks import CANDIDATES, FORMS, compare, rule
from .line_data import EVIDENCE, independent
from .pairs import integrate
from .quadrature import weak
from .ports import cases
from .study import Study, hybrid


def solver(method):
    """Keep the existing parallel shortcut and vary only nearby quadrature."""
    name = method.removesuffix("-auto")
    return Study(partial(hybrid, rule=rule(name, analytic=name == method)))


def scaled_wire(case, solver):
    """Scale horizontal and vertical dimensions of two existing controls."""
    name, feed = {"helix": ("wire/helix_cone", 10), "test299": ("public/test299", 150)}[case]
    deck = next(c for c, _, _ in programs() if c.name == name)
    model = parse_program(deck.data, dialect=deck.dialect).executions[0].model
    raw = Wires.from_model(model)
    sampling = Sampling.from_counts(tuple(w.n for w in model.wires), 1)
    ground = Conditions(ground=PerfectGround()) if case == "test299" else Conditions()
    drive = sampling.voltage_on_segment(feed, 1.0)

    def impedance(x):
        scale = torch.stack((x[0], x[0], x[1]))
        wires = Wires(tuple(p * scale for p in raw.points_m), raw.ends, raw.radii_m)
        system = solver.prepare(wires, sampling, x.new_tensor(model.f * 1e6), conditions=ground)
        return 1 / system.excite((drive,)).port_currents_a[0]

    return model.n, impedance, deck


def ports(*, installed=False):
    with (EVIDENCE / "ports.csv").open() as f:
        reference = [r for r in csv.DictReader(f) if r["method"] == "hybrid"]
    for name, fn, x, _, _ in cases():
        records = [r for r in reference if r["case"] == name]
        first = records[0]
        target = complex(float(first["reference_r_ohm"]), float(first["reference_x_ohm"]))
        for method in (("galerkin_edges",) if installed else ("hybrid", *FORMS, "edges-12")):
            point = x.clone().requires_grad_()
            z = fn(Galerkin(integration="edges") if installed else solver(method), point)
            dx = torch.autograd.grad(z.imag, point)[0].reshape(-1).tolist()
            for record, value in zip(records, dx, strict=True):
                err = abs(value - float(record["reference_dx_ohm_per_unit"]))
                yield (
                    name,
                    method,
                    abs(z.item() - target),
                    record["dimension"],
                    record["unit"],
                    value,
                    err,
                )


def decks():
    for case, _, count in programs():

        def run(name):
            return solver(name).simulate(case.data, dialect=case.dialect)

        prior = run("hybrid")
        for method in CANDIDATES:
            yield case.name, method, count, *_errors(prior, run(method))


def angled_pairs():
    """Extract the actual nonparallel near interactions, including image pairs."""
    inputs = {}

    def capture(delta, u, v, S, T, a):
        angled = (u != v).any(-1) & (u != -v).any(-1)
        for row in zip(
            delta[angled], u[angled], v[angled], S[angled], T[angled], a[angled], strict=True
        ):
            inputs[len(inputs) + 1] = dict(
                zip(("delta", "u", "v", "S", "T", "a"), (q.tolist() for q in row), strict=True)
            )
        return weak(delta, u, v, S, T, a)

    study = Study(partial(hybrid, rule=partial(integrate, near=capture)))
    for case, _, _ in programs():
        inputs = {}
        with torch.no_grad():
            study.simulate(case.data, dialect=case.dialect)
        if inputs:
            yield case.name, inputs


def pair_inputs():
    return {f"{case}/{i}": p for case, group in angled_pairs() for i, p in group.items()}


def pairs():
    """Compare each local block before reciprocal averaging or the linear solve."""
    for name, inputs in angled_pairs():
        ref, drift = independent(inputs)
        for method in ("hybrid", *FORMS, "weak-12", "regular-12", "edges-12"):
            rows = list(compare(inputs, ref, rule(method)))
            worst = max(rows, key=lambda r: r.scaled)
            misses = sum(r.misses for r in rows)
            if misses and method in CANDIDATES:
                raise ArithmeticError((name, method, worst))
            yield (
                name,
                method,
                len(rows),
                drift,
                max(r.value_abs for r in rows),
                max(r.derivative_abs for r in rows),
                worst.scaled,
                misses,
                worst.pair,
                worst.worst_axis,
                worst.row,
                worst.column,
                sum(r.near_zero_count for r in rows),
                max(r.near_zero_abs for r in rows),
            )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument(
        "--decks", action="store_true", help="compare current and impedance on eligible decks"
    )
    mode.add_argument(
        "--pairs",
        action="store_true",
        help="check individual close nonparallel pairs from those decks",
    )
    mode.add_argument(
        "--pair-inputs",
        action="store_true",
        help="export nonparallel near pairs for the independent evaluator",
    )
    mode.add_argument(
        "--installed",
        action="store_true",
        help="check installed analytical edges on the port controls",
    )
    args = parser.parse_args()
    if args.pair_inputs:
        print(json.dumps(pair_inputs()))
        sys.exit(0)
    out = csv.writer(sys.stdout, lineterminator="\n")
    if args.pairs:
        out.writerow(
            [
                "case",
                "form",
                "pairs",
                "reference_drift",
                "value_abs",
                "derivative_abs",
                "scaled",
                "misses",
                "worst_pair",
                "worst_axis",
                "row",
                "column",
                "near_zero_count",
                "near_zero_abs",
            ]
        )
        rows = pairs()
    elif args.decks:
        out.writerow(
            [
                "case",
                "form",
                "actions",
                "max_current_ratio",
                "max_z_change_ohm",
                "max_scaled_change",
            ]
        )
        rows = decks()
    else:
        out.writerow(
            ["case", "form", "abs_z_error_ohm", "parameter", "unit", "slope", "abs_slope_error"]
        )
        rows = ports(installed=args.installed)
    for row in rows:
        out.writerow(row)
        sys.stdout.flush()
