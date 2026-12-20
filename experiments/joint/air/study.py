"""Compare the first variations of the joint operators with fields in empty air."""

import argparse
import math
from dataclasses import asdict, replace
from pathlib import Path

from experiments.physics.joint.evidence import complex_columns, number, read, save

HERE = Path(__file__).resolve().parent
REFERENCE = HERE.parents[1] / "physics" / "plate"
ANCHOR = dict(around=12, level=2, plate=20, block=6, order=12, mutual=6)
CHANGES = {
    "axial": dict(level=3),
    "polygon": dict(around=16),
    "plate": dict(plate=24),
    "cube": dict(block=8),
    "assembly": dict(order=14),
    "mutual": dict(mutual=5),
}
STEPS = (0.001, 0.0005, 0.00025)


def columns(result):
    steps, residual = result.pop("steps"), result.pop("residual")
    return dict(steps=steps, residual=residual, **complex_columns(**result))


def measure(s, case):
    modes = ("bare", "plate", "omit") if case == "anchor" else ("bare", "plate")
    for mode in modes:
        r = s.evaluate(plate=mode != "bare", omit=mode == "omit")
        yield dict(case=case, mode=mode, **asdict(s.grid), **columns(r))


def study(out):
    """Generate raw evidence with the installed solver. Cache only the anchor."""
    from .model import Mesh, System

    center = System(Mesh(**ANCHOR), log=True).assemble()
    rows = list(measure(center, "anchor"))
    save(out / "measure.csv", rows)
    moves = [
        dict(mode=mode, shift_m=shift, **columns(r))
        for mode, shift, r in center.displacements(STEPS)
    ]
    save(out / "moves.csv", moves)
    for case, options in CHANGES.items():
        print(case, flush=True)
        trial = System(replace(center.grid, **options), center, log=True).assemble()
        rows.extend(measure(trial, case))
        del trial
        save(out / "measure.csv", rows)
    return rows, moves


def assess(rows, moves):
    """Sum absolute refinement changes and keep the negative control separate."""
    reference = {r["mode"]: r for r in read(REFERENCE / "metal.csv") if r["case"] == "anchor"}
    ref_spread = read(REFERENCE / "spread.csv")
    total = next(r for r in ref_spread if r["case"] == "total")
    data = {(r["case"], r["mode"]): r for r in rows}
    shifted = {(float(r["shift_m"]), r["mode"]): r for r in moves}

    modes = ("bare", "plate")
    expected = {(case, mode) for case in ("anchor", *CHANGES) for mode in modes} | {
        ("anchor", "omit")
    }
    expected_moves = {(x, mode) for h in STEPS for x in (h, -h) for mode in modes}
    if len(data) != len(rows) or set(data) != expected:
        raise ValueError("missing, duplicate or unexpected surface solve")
    if len(shifted) != len(moves) or set(shifted) != expected_moves:
        raise ValueError("missing, duplicate or unexpected displacement")
    for (case, mode), r in data.items():
        if {k: int(r[k]) for k in ANCHOR} != ANCHOR | CHANGES.get(case, {}):
            raise ValueError(f"unexpected resolution for {case} {mode}")
    for r in rows + moves:
        if not (0 <= float(r["residual"]) < 2e-9 and 1 <= int(r["steps"]) <= 20):
            raise ArithmeticError("unconverged surface solve")
        if not all(math.isfinite(float(v)) for k, v in r.items() if k.endswith(("_re", "_im"))):
            raise ArithmeticError("nonfinite observation")

    def centered(h):
        def slope(mode):
            return (number(shifted[h, mode], "S") - number(shifted[-h, mode], "S")) / (2 * h)

        return slope("plate") - slope("bare")

    results = []
    for name, tolerance, limit in (("S", 1.0, 0.3), ("Tx", 3.0, 1.0)):

        def delta(case, mode="plate"):
            return number(data[case, mode], name) - number(data[case, "bare"], name)

        ref = number(reference["plate"], name) - number(reference["bare"], name)
        value = delta("anchor")
        omitted = delta("anchor", "omit")
        change = {key: abs(delta(key) - value) for key in CHANGES}
        change["differencing"] = 0.0
        if name == "Tx":
            half, quarter = (centered(h) for h in STEPS[-2:])
            change["differencing"] = abs(half - quarter) + abs(quarter - value)
        change["reference"] = math.fsum(
            abs(float(r[name])) for r in ref_spread if r["case"] != "total"
        )
        if not math.isclose(change["reference"], float(total[name]), rel_tol=1e-12):
            raise ValueError(f"inconsistent reference spread for {name}")
        spread = math.fsum(change.values())
        pct = 100 / abs(ref) if ref else math.nan
        error, negative = abs(value - ref), abs(omitted - ref)
        status = "unresolved"
        if abs(ref) > 10 * spread and spread * pct < limit:
            status = "pass" if error * pct < tolerance < negative * pct else "fail"
        errors = {
            mode + "_pct": 100
            * abs(number(data["anchor", mode], name) / number(reference[mode], name) - 1)
            for mode in modes
        }
        results.append(
            dict(
                quantity=name,
                status=status,
                **complex_columns(reference=ref, candidate=value, omission=omitted),
                **errors,
                error=error,
                error_pct=error * pct,
                omit_pct=negative * pct,
                combined_pct=spread * pct,
                **{"spread_" + key + "_pct": x * pct for key, x in change.items()},
            )
        )
    return results


def recorded(directory=HERE):
    """Recompute the decisions from raw tables using only the standard library."""
    path = Path(directory)
    return assess(read(path / "measure.csv"), read(path / "moves.csv"))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--run", type=Path, help="regenerate tables in this directory")
    mode.add_argument("--read", type=Path, default=HERE, help="check saved observations")
    args = parser.parse_args()
    if args.run:
        out = args.run.resolve()
        out.mkdir(parents=True, exist_ok=True)
        result = assess(*study(out))
        save(out / "comparison.csv", result)
    else:
        result = recorded(args.read)
    for r in result:
        print(
            f"{r['quantity']} {r['status']}   error {r['error_pct']:.4f}%"
            f"   combined spread {r['combined_pct']:.4f}%   omission {r['omit_pct']:.2f}%"
        )


if __name__ == "__main__":
    main()
