"""Replay the two Maxwell calculations and their comparison with the line solver."""

from math import isfinite
from pathlib import Path
from ..delta.curves import read

HERE = Path(__file__).resolve().parent


def wave(r):
    return (
        complex(float(r["p_re"]), float(r["p_im"])),
        complex(float(r["ratio_re"]), float(r["ratio_im"])),
    )


def cross():
    truths = read(HERE.parent / "guided_ref/results.csv")
    expected = {
        (name, mode)
        for name in ("equal", "unequal", "lossy")
        for mode in ("differential", "common")
        if (name, mode) != ("lossy", "common")
    }
    key = {(r["case"], r["mode"]): wave(r) for r in truths}
    if len(truths) != 5 or set(key) != expected:
        raise ValueError("missing source-solution modes")
    saved = read(HERE / "predictions.csv")
    values = {(r["case"], r["mode"], int(r["order"])): wave(r) for r in saved}
    if (
        len(saved) != 15
        or len(values) != 15
        or not all(0 <= float(r["residual"]) < 1e-9 for r in saved)
    ):
        raise ValueError("invalid cylindrical table")
    for kind in ("cross", "step"):
        phase, loss, ratio = [], [], []
        for branch, (p_ref, r_ref) in key.items():
            p, r = values[(*branch, 24)]
            if kind == "step":
                p_ref, r_ref = values[(*branch, 12)]
            phase.append(abs(p.real / p_ref.real - 1))
            ratio.append(abs(r / r_ref - 1))
            if branch[0] == "lossy":
                loss.append(abs(p.imag / p_ref.imag - 1))
        for errors, limit in ((phase, 1e-5), (loss, 1e-3), (ratio, 1e-3)):
            if not all(x < (limit / 5 if kind == "step" else limit) for x in errors):
                raise ArithmeticError("mode test failed")
        print(
            f"{kind} relative phase {max(phase):.4g}, loss {max(loss):.4g}, ratio {max(ratio):.4g}"
        )


def sweep():
    data = read(HERE / "sweep.csv")
    plan = [(1.0, k) for k in (1e-5, 1e-4, 1e-3, 0.01, 0.05, 0.10, 0.14)] + [
        (d, 0.012 * d) for d in (0.625, 0.80, 1.0, 1.50, 2.50, 5.0, 10.0)
    ]
    groups = ("equal", "unequal", "lossy")
    if [(r["case"], float(r["D"]), float(r["kD"])) for r in data] != [
        (c, d, k) for c in groups for d, k in plan
    ]:
        raise ValueError("unexpected sweep")
    samples = {case: [] for case in groups}
    for item in data:
        case = item["case"]
        r = {k: float(v) for k, v in item.items() if k != "case" and v != ""}
        p = complex(r["wave"], -r["wave_loss"])
        pm = complex(r["matched"], -r["matched_loss"])
        ratio = complex(r["ratio_re"], r["ratio_im"])
        rm = complex(r["matched_ratio_re"], r["matched_ratio_im"])
        if not (
            all(isfinite(x) for x in r.values())
            and p.real > 1
            and ratio.real < 0
            and 0 <= r["static_check"] < 2e-9
            and 0 <= r["residual"] < 1e-9
            and 0 <= r["ratio_step"] < 1e-6
            and 0 <= r["p_step"] < 1e-7
            and abs(r["imbalance"] - abs((1 + ratio) / (1 - ratio))) < 1e-13
            and abs(r["phase_pct"] - 100 * (p.real / r["quasi"] - 1)) < 1e-10
        ):
            raise ArithmeticError("invalid sweep record")
        if case == "lossy":
            if not (
                r["quasi_loss"] > 0
                and p.imag < 0
                and abs(r["loss_pct"] - 100 * (-p.imag / r["quasi_loss"] - 1)) < 1e-9
            ):
                raise ArithmeticError("wrong attenuation")
        elif abs(p.imag) > 1e-10 or r["quasi_loss"] != 0:
            raise ArithmeticError("loss in a lossless solution")
        if case == "equal" and r["imbalance"] > 1e-10:
            raise ArithmeticError("lost reflection symmetry")
        if r["kD"] <= 0.001 and max(abs(pm - p), abs(ratio - rm)) > 1e-7:
            raise ArithmeticError("check asymptotic prediction")
        samples[case].append(r)
    for case, group in samples.items():

        def peak(key, group=group):
            return max(abs(r.get(key, 0)) for r in group)

        print(
            f"{case} maximum phase {peak('phase_pct'):.6g}%, attenuation {peak('loss_pct'):.6g}%, "
            f"|sum/diff| {100 * peak('imbalance'):.6g}%, "
            f"static {peak('static_check'):.3g}, order changes {peak('p_step'):.3g}, {peak('ratio_step'):.3g}"
        )


if __name__ == "__main__":
    cross()
    sweep()
