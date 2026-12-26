"""Choose three rod lengths and a separate mast position over 432–438 MHz.

List independent jobs with --cases, evaluate one with --case INDEX, and
reduce a JSON array of their readings with --replay FILE. Running without
arguments evaluates the full training grid and emits readings and selection.
Use --refine when evaluating jobs for a finer mesh and quadrature.
"""

import argparse
import json
from itertools import product
from math import isfinite

import torch

if __package__:
    from .installed_beam import STOCK_MM, beam, pattern, solve
else:
    from installed_beam import STOCK_MM, beam, pattern, solve


MIN_GAIN_DBI, MAX_SWR = 6.5, 2
DESIGN_SWR = 1.8  # Nominal screen for a second choice with matching headroom.
FREQUENCIES_HZ = (432_000_000, 435_000_000, 438_000_000)
MAST_X_MM = (None, -70, 70)
# Reflector, driven, director.
CANDIDATES_MM = tuple(product(
    (345, 349, 353, 357), (320, 324, 328), (286, 290, 294, 298)
))
DEFAULT_MESH = dict(level=1, m=1, order=8, mutual_order=6)
REFINED_MESH = dict(level=2, m=2, order=10, mutual_order=7)


def training_cases():
    """Return JSON-ready jobs in stable index order, including the stock control."""
    return [
        dict(lengths_mm=lengths, mast_x_mm=mast, frequency_hz=frequency)
        for lengths, mast, frequency in product(
            (*CANDIDATES_MM, STOCK_MM), MAST_X_MM, FREQUENCIES_HZ
        )
    ]


def evaluate_case(case, *, level=1, m=1, order=8, mutual_order=6):
    """Solve one job once and return its identifiers and two-direction metrics."""
    mast = case["mast_x_mm"]
    port, passive = beam(boom=mast is not None, mast_x_mm=mast,
                         lengths_mm=case["lengths_mm"], level=level, m=m)
    solution = solve(port, passive, frequency_hz=case["frequency_hz"],
                     order=order, mutual_order=mutual_order)
    return dict(case, mesh=dict(level=level, m=m, order=order, mutual_order=mutual_order),
                **pattern(solution, rear=False))


def _key(case):
    return tuple(case["lengths_mm"]), case["mast_x_mm"], case["frequency_hz"]


def _summary(lengths, masts, readings):
    conditions = list(product(masts, FREQUENCIES_HZ))
    band = [readings[lengths, mast, frequency] for mast, frequency in conditions]
    wanted = min(row[0] for row in band)
    swr = max(row[2] for row in band)
    margins = [w - i for w, i, _ in band]
    limiting = min(range(len(band)), key=margins.__getitem__)
    mast, frequency = conditions[limiting]
    return dict(
        lengths_mm=lengths, mast_x_mm=masts[0] if len(masts) == 1 else None,
        cuts_mm=tuple(stock - length for stock, length in zip(STOCK_MM, lengths)),
        min_wanted_dbi=wanted, max_swr=swr, feasible=wanted >= MIN_GAIN_DBI and swr <= MAX_SWR,
        worst_margin_db=margins[limiting],
        limiting_case=dict(lengths_mm=lengths, mast_x_mm=mast, frequency_hz=frequency),
    )


def _best(summaries, max_swr=MAX_SWR):
    # Stable table order breaks ties within a configuration; -70 precedes +70.
    return max((row for row in summaries if row and row["feasible"] and row["max_swr"] <= max_swr),
               key=lambda row: row["worst_margin_db"], default=None)


def checked_reading(record, mesh):
    """Require one discretization and physically meaningful readings per replay."""
    signature = record.get("mesh")
    if (not isinstance(signature, dict) or signature.keys() != DEFAULT_MESH.keys()
            or any(type(v) is not int or v < (0 if k == "m" else 1)
                   for k, v in signature.items())):
        raise ValueError("invalid mesh signature")
    if mesh is not None and mesh != signature:
        raise ValueError("mixed meshes in one replay")
    wanted, other, swr = (record[k] for k in ("gain_0_dbi", "gain_135_dbi", "swr"))
    if not isfinite(wanted - other):
        raise ValueError("invalid gain")
    if not isfinite(swr) or swr < 1:
        raise ValueError("invalid SWR")
    return signature, (wanted, other, swr)


def reduce_training(records):
    """Rank fixed holes, a selectable hole and a build that must work on both."""
    if isinstance(records, dict):
        records = records["records"]
    expected = {_key(case) for case in training_cases()}
    readings = {}
    mesh = None
    for record in records:
        try:
            key = _key(record)
            if key not in expected or key in readings:
                raise ValueError(f"unexpected or duplicate reading: {key}")
            mesh, readings[key] = checked_reading(record, mesh)
        except (KeyError, TypeError, OverflowError) as exc:
            raise ValueError("malformed training case") from exc
    if readings.keys() != expected:
        raise ValueError(f"missing {len(expected - readings.keys())} training readings")

    def choices(masts):
        return [_summary(lengths, masts, readings) for lengths in CANDIDATES_MM]

    rods, minus, plus = (choices((mast,)) for mast in MAST_X_MM)
    either = choices(MAST_X_MM[1:])
    return dict(
        mesh=mesh, rods_only=_best(rods), mast_minus_70=_best(minus), mast_plus_70=_best(plus),
        installed=_best(minus + plus), either_hole=_best(either),
        with_headroom=_best(minus + plus, DESIGN_SWR),
        either_with_headroom=_best(either, DESIGN_SWR),
        baseline=[_summary(STOCK_MM, (mast,), readings) for mast in MAST_X_MM],
    )


def main(argv=None):
    torch.set_num_threads(1)
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--cases", action="store_true", help="list jobs in zero-based order")
    mode.add_argument("--case", type=int, help="evaluate one job by zero-based index")
    mode.add_argument("--replay", help="reduce a saved JSON array of readings")
    parser.add_argument("--refine", action="store_true", help="use finer mesh and quadrature")
    args = parser.parse_args(argv)
    if args.replay == "":
        parser.error("--replay must not be empty")
    mesh = REFINED_MESH if args.refine else DEFAULT_MESH
    cases = training_cases()
    if args.cases:
        result = cases
    elif args.case is not None:
        if not 0 <= args.case < len(cases):
            parser.error(f"--case must be between 0 and {len(cases) - 1}")
        result = evaluate_case(cases[args.case], **mesh)
    elif args.replay is not None:
        try:
            with open(args.replay, encoding="utf-8") as saved:
                result = reduce_training(json.load(saved))
        except (OSError, ValueError, KeyError, TypeError) as exc:
            parser.error(str(exc))
    else:
        records = [evaluate_case(case, **mesh) for case in cases]
        result = dict(records=records, selection=reduce_training(records))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
