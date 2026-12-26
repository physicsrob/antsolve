"""Check the selected rod lengths against cutting errors and a separate mast drawing."""

import argparse
import json
from itertools import product
from math import isfinite

import torch

if __package__:
    from . import optimize_installed as search
    from .installed_beam import beam, pattern, solve
else:
    import optimize_installed as search
    from installed_beam import beam, pattern, solve


CUTS = {
    "stock": search.STOCK_MM, "isolated": (345, 320, 294),
    "mounted": (349, 320, 298), "either": (345, 320, 298),
    "margin": (349, 320, 294),
}
MOUNTS = {"mast_minus_70": -70, "mast_plus_70": 70}
FREQUENCIES_HZ = (432_000_000, 433_500_000, 436_500_000, 438_000_000)
CUT_ERRORS = {"nominal": (0, 0, 0)}
CUT_ERRORS.update({
    "".join(signs): tuple(1 if sign == "+" else -1 for sign in signs)
    for signs in product("-+", repeat=3)
})


def check_training_selection(result):
    """Check the frozen cuts against a refined search or its replay."""
    if "records" in result:
        result = search.reduce_training(result)
    else:
        result = result.get("selection", result)
    if result.get("mesh") != search.REFINED_MESH:
        raise ValueError("training selection requires the refined mesh, "
                         "rerun optimize_installed.py with --refine")
    for cut, key in (("isolated", "rods_only"), ("mounted", "installed"),
                     ("either", "either_hole"), ("margin", "with_headroom")):
        if not result.get(key) or tuple(result[key]["lengths_mm"]) != CUTS[cut]:
            raise ValueError(f"training selection {key} does not match frozen {cut} cuts")
    for key in ("installed", "with_headroom"):
        if result[key]["mast_x_mm"] != MOUNTS["mast_plus_70"]:
            raise ValueError(f"training selection {key} must use mast_x_mm=70")


def holdout_cases():
    """Emit matched jobs in stable order, with + meaning 1 mm longer tip to tip."""
    return [
        dict(name=f"{cut}/{mount}/{frequency}/{error}", cut=cut, mount=mount,
             mast_x_mm=MOUNTS[mount], frequency_hz=frequency, error=error,
             lengths_mm=[length + delta for length, delta in zip(CUTS[cut], CUT_ERRORS[error])])
        for cut, mount, frequency, error in product(CUTS, MOUNTS, FREQUENCIES_HZ, CUT_ERRORS)
        if cut != "stock" or error == "nominal"
    ]


def evaluate_case(case, *, level=1, m=1, order=8, mutual_order=6):
    """Return a case and its five scalar readings for one refinement setting."""
    port, passive = beam(boom=True, mast_x_mm=case["mast_x_mm"],
                         lengths_mm=case["lengths_mm"], level=level, m=m)
    solution = solve(port, passive, frequency_hz=case["frequency_hz"],
                     order=order, mutual_order=mutual_order)
    return dict(case, mesh=dict(level=level, m=m, order=order, mutual_order=mutual_order),
                **pattern(solution))


def reduce_holdout(records):
    """Reduce one complete refinement grid per call, breaking ties in case order."""
    if isinstance(records, dict):
        records = records["records"]
    expected = {case["name"]: case for case in holdout_cases()}
    readings = {}
    mesh = None
    for record in records:
        name = record.get("name")
        if name not in expected or any(record.get(k) != v for k, v in expected[name].items()):
            raise ValueError(f"unexpected case: {name!r}")
        if name in readings:
            raise ValueError(f"duplicate reading: {name}")
        mesh, (wanted, interferer, swr) = search.checked_reading(record, mesh)
        rear, angle = record["rear_gain_dbi"], record["rear_angle_deg"]
        margin = wanted - interferer
        if not isfinite(rear) or not 90 <= angle <= 270:
            raise ValueError(f"invalid rear maximum: {name}")
        readings[name] = margin, wanted, swr, rear, angle
    if expected.keys() != readings.keys():
        raise ValueError(f"missing {len(expected.keys() - readings.keys())} holdout readings")

    def limits(names):
        margin = min(names, key=lambda name: readings[name][0])
        gain = min(names, key=lambda name: readings[name][1])
        swr = max(names, key=lambda name: readings[name][2])
        rear = max(names, key=lambda name: readings[name][3])
        return dict(
            worst_margin_db=readings[margin][0], limiting_case=expected[margin],
            min_wanted_dbi=readings[gain][1], gain_case=expected[gain],
            max_swr=readings[swr][2], swr_case=expected[swr],
            feasible=readings[gain][1] >= search.MIN_GAIN_DBI and readings[swr][2] <= search.MAX_SWR,
            rear_gain_dbi=readings[rear][3], rear_angle_deg=readings[rear][4],
            rear_case=expected[rear],
        )

    result = dict(mesh=mesh)
    for cut in CUTS:
        names = [name for name, case in expected.items() if case["cut"] == cut]
        result[cut] = {
            mount: limits([name for name in names if expected[name]["mount"] == mount])
            for mount in MOUNTS
        }
        result[cut]["both_holes"] = limits(names)
    return result


def main(argv=None):
    torch.set_num_threads(1)
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--cases", action="store_true", help="list the checks")
    mode.add_argument("--case", help="solve one named check")
    mode.add_argument("--replay", help="reduce saved readings")
    parser.add_argument("--refine", action="store_true", help="use finer mesh and quadrature")
    parser.add_argument("--training-selection", help="verify the cut list against a refined search")
    args = parser.parse_args(argv)
    for option in ("case", "replay", "training-selection"):
        if getattr(args, option.replace("-", "_")) == "":
            parser.error(f"--{option} must not be empty")
    cases = holdout_cases()
    mesh = search.REFINED_MESH if args.refine else search.DEFAULT_MESH
    try:
        if args.training_selection is not None:
            with open(args.training_selection, encoding="utf-8") as saved:
                check_training_selection(json.load(saved))
        if args.cases:
            result = cases
        elif args.case is not None:
            by_name = {case["name"]: case for case in cases}
            if args.case not in by_name:
                parser.error(f"unknown case: {args.case}")
            result = evaluate_case(by_name[args.case], **mesh)
        elif args.replay is not None:
            with open(args.replay, encoding="utf-8") as saved:
                result = reduce_holdout(json.load(saved))
        else:
            records = [evaluate_case(case, **mesh) for case in cases]
            result = dict(records=records, checks=reduce_holdout(records))
    except (OSError, KeyError, TypeError, AttributeError, ValueError) as exc:
        parser.error(str(exc))
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
