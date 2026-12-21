"""Fit separate G and B graph markers, then predict withheld observations."""

from argparse import ArgumentParser
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, minimize_scalar

from ..delta.check import write
from ..delta.curves import read
from .circuit import MODELS, PLOTS, bounds, features, fit, markers, response, simulation

HERE = Path(__file__).resolve().parent
CONTROLS = ("sheet", "shunt", "series", "axis")


def score(model, params, rows):
    """Signed error at plotted x and signed gap to the whole reading rectangle."""
    lo, hi = bounds(model, params, rows)
    prediction = rows.pick(response(model, rows.x, params))
    gap = np.maximum(lo - rows.y - rows.dy, 0) - np.maximum(rows.y - rows.dy - hi, 0)
    return prediction - rows.y, gap


def folds(rows):
    for imag, part in enumerate("GB"):
        for band, a, b in (("lower", 0.370, 0.413), ("upper", 0.452, 0.490)):
            kept_out = (rows.imag == imag) & (rows.x >= a) & (rows.x <= b)
            assert kept_out.sum() >= 2
            yield part + "_" + band, kept_out


def metrics(prefix, errors, gaps):
    errors, gaps = np.asarray(errors), np.asarray(gaps)
    return {
        prefix + "n": len(errors),
        prefix + "rms_mS": np.sqrt(np.mean(errors**2)),
        prefix + "misses": np.count_nonzero(gaps),
        prefix + "worst_mS": max(abs(gaps)),
    }


def evaluate(plot, source, model, rows):
    if source in CONTROLS[1:]:
        # These are paired sensitivity controls. Start at the nominal fit
        # on the same graph grid without introducing the known perturbation.
        baseline = next(
            r for r in read(HERE / "controls.csv") if r["plot"] == plot and r["model"] == model
        )
        start = [float(baseline[k]) for k in ("p", "g_mS", "Q", "C_pF")]
        params, cost = fit(model, rows, starts=(start,))
    else:
        params, cost = fit(model, rows)
    errors, gaps = score(model, params, rows)
    record = dict(
        plot=plot,
        source=source,
        model=model,
        p=params[0],
        g_mS=params[1],
        Q=params[2],
        C_pF=params[3] if len(params) == 4 else 0,
        **features(model, params),
        distance_rms=cost,
        **metrics("", errors, gaps),
    )
    if source in CONTROLS[1:]:
        return record, []
    detail = []
    by_block = []
    fits = []
    for fold, held in folds(rows):
        block = rows.subset(held)
        theta, _ = fit(model, rows.subset(~held))
        fits.append(theta)
        miss = score(model, theta, block)
        by_block.append(miss)
        for i, (err, gap) in enumerate(zip(*miss, strict=True)):
            detail.append(
                dict(
                    plot=plot,
                    model=model,
                    fold=fold,
                    x=block.x[i],
                    y_mS=block.y[i],
                    predicted_mS=block.y[i] + err,
                    error_mS=err,
                    gap_mS=gap,
                )
            )
    record.update(metrics("flank_", *np.hstack(by_block)))
    if source == "graph":
        single = []
        for i in range(len(rows.x)):
            held = np.arange(len(rows.x)) == i
            theta, _ = fit(model, rows.subset(~held))
            fits.append(theta)
            single.append(score(model, theta, rows.subset(held)))
        record.update(metrics("loo_", *np.hstack(single)))
    trials = np.vstack([params, *fits])
    lower = [0.36, 5, 2, 0][: len(params)]
    upper = [0.50, 30, 20, 2][: len(params)]
    active = (trials < np.array(lower) + 1e-6) | (trials > np.array(upper) - 1e-6)
    record["bound_hits"] = active.any(axis=1).sum()
    return record, detail


def direct(case):
    """True features of the interpolated swept control, before resampling."""

    def g(x):
        return simulation(x, case).real

    x0 = brentq(lambda x: simulation(x, case).imag, 0.39, 0.45)
    xp = minimize_scalar(
        lambda x: -g(x), method="bounded", bounds=(0.39, 0.45), options={"xatol": 1e-12}
    ).x
    peak = g(xp)
    lo = brentq(lambda x: g(x) - peak / 2, 0.32, xp)
    hi = brentq(lambda x: g(x) - peak / 2, xp, 0.55)
    return dict(
        source=case,
        x_peak=xp,
        peak_mS=peak,
        width_fraction=(hi - lo) / xp,
        x_zero=x0,
        R_zero_ohm=1000 / g(x0),
    )


def save(path, rows):
    def clean(v):
        return f"{v:.9g}" if isinstance(v, (float, np.floating)) else v

    write(path, [{k: clean(v) for k, v in row.items()} for row in rows])


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    group = parser.add_mutually_exclusive_group()
    group.add_argument(
        "--controls",
        action="store_true",
        help="cross-check all four circuits on the simulated dipole",
    )
    group.add_argument(
        "--effects", action="store_true", help="fit the three known changes to Chu+C"
    )
    args = parser.parse_args()
    sources = CONTROLS[1:] if args.effects else ("sheet",) if args.controls else ("graph",)
    records, shoulders = [], []
    for case in sources:
        for name in PLOTS:
            data = markers(name)
            if case != "graph":
                data = data.with_values(simulation(data.x, case))
            for model in ("Chu+C",) if args.effects else MODELS:
                result, held = evaluate(name, case, model, data)
                records.append(result)
                shoulders.extend(held)
                print(
                    case,
                    name,
                    model,
                    *[
                        result.get(k, "–")
                        for k in ("misses", "flank_misses", "loo_misses", "bound_hits")
                    ],
                    flush=True,
                )
        if args.write:
            if args.effects:
                save(HERE / "effects.csv", records)
            elif args.controls:
                save(HERE / "controls.csv", records)
                save(HERE / "direct.csv", [direct(key) for key in CONTROLS])
            else:
                save(HERE / "fits.csv", records)
                save(HERE / "shoulders.csv", shoulders)


if __name__ == "__main__":
    main()
