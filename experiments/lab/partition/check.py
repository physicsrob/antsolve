"""Check the spatial integrals, endpoint identities and archived controls without SciPy."""

import csv
from math import isfinite, log
from pathlib import Path

HERE = Path(__file__).parent


def rows(file):
    with (HERE / (file + ".csv")).open(newline="") as source:
        for record in csv.DictReader(source):
            result = {}
            for k, v in record.items():
                if k in ("case", "component", "kind") or v == "":
                    result[k] = v
                else:
                    result[k] = float(v)
                    if not isfinite(result[k]):
                        raise ValueError(f"nonfinite value in {file} at {k}")
            yield result


LIMITS = {}


def check(label, error, tolerance):
    if not abs(error) < tolerance:
        raise ValueError(f"{label} reached {error} against {tolerance}")
    LIMITS[label] = max(LIMITS.get(label, 0.0), abs(error))


def path():
    states = list(rows("tracking"))
    if len(states) != 17 or states[0]["eps"] != 1 or abs(states[-1]["eps"] - 2.3) > 1e-12:
        raise ValueError("missing endpoints or path nodes")
    for a, b in zip(states[:-1], states[1:], strict=True):
        if not (b["MHz"] < a["MHz"] and b["eps"] > a["eps"]):
            raise ValueError("discontinuous resonance path")
    df = states[-1]["MHz"] - states[0]["MHz"]
    dg = states[-1]["G_mS"] - states[0]["G_mS"]
    integral = 0.0
    for r in states:
        if not r["dB_df"] < 0 or not r["G_mS"] > 0:
            raise ValueError("expected a descending passive crossing")
        check("root B (mS)", r["B_mS"], 1e-5)
        check("linear residual", r["residual"], 1e-5)
        check("implicit dB", r["dB_df"] * r["df_de"] + r["dB_de"], 1e-10)
        check("implicit dG", r["dG_df"] * r["df_de"] + r["dG_de"] - r["dG_zero_de"], 1e-10)
        integral += r["w"] * (1 - 1 / 2.3) * r["eps"] ** 2 * r["df_de"]
    check("path shift (MHz)", integral - df, 0.01)

    regions = list(rows("regions"))
    keys = {(a["component"], a["r1_mm"], a["z1_mm"]) for a in regions}
    if len(keys) != 60 or len(regions) != 60:
        raise ValueError("incomplete spatial partition")
    for r in regions:
        if abs(r["df_flush"]) > r["bound_flush"] + 1e-12:
            raise ValueError("reaction exceeds its absolute field integral")
        check("quadrature per box (MHz)", r["integral_MHz"] - r["integral8_MHz"], 0.001)
    for col in ("integral_MHz", "pair_MHz"):
        check("spatial shift (MHz)", sum(r[col] for r in regions) - df, 0.01)
    for col in ("integral_mS", "pair_mS"):
        check("conductance (mS)", sum(r[col] for r in regions) - dg, 0.002)
    for col, i in (("df_air", 0), ("df_flush", -1)):
        check("endpoint tangent", sum(r[col] for r in regions) - states[i]["df_de"], 1e-9)
    print(f"Total {df:+.5f} MHz, {dg:+.5f} mS")
    for label, test in (
        ("Er", lambda r: r["component"] == "Er"),
        ("Ez", lambda r: r["component"] == "Ez"),
        ("inner 50 um", lambda r: r["r2_mm"] < 0.366),
        ("centre 4 mm", lambda r: r["z2_mm"] <= 4),
        ("outer half", lambda r: r["z1_mm"] >= 50.8 - 1e-6),
        ("tips 4 mm", lambda r: r["z1_mm"] >= 97.6 - 1e-6),
        ("tips 1 mm", lambda r: r["z1_mm"] >= 100.6 - 1e-6),
    ):
        subset = [r for r in regions if test(r)]
        part = sum(r["integral_MHz"] for r in subset)
        phase = sum(r["df_flush"] for r in subset) / sum(r["bound_flush"] for r in subset)
        print(
            f"{label:12} {part:+.5f} MHz ({100 * part / df:.3f}%) "
            f"quadrature share {50 * (1 - phase):.3f}%"
        )
    print(
        f"Film volume {100 * (0.365**2 - 0.315**2) / (1.85**2 - 0.315**2):.3f}% and log share {100 * log(0.365 / 0.315) / log(1.85 / 0.315):.3f}%"
    )


def shifts():
    archive = {r["case"]: r for r in rows("../delta/crossings")}
    data = {(r["case"], r["level"]): r for r in rows("shifts")}
    base = {"flush", "eps20", "film", "feed1", "feed4", "tips1", "tips2", "tips4", "tips8"}
    if set(data) != {(k, 1) for k in base} | {(k, 2) for k in base - {"eps20", "tips2"}}:
        raise ValueError("missing exposure controls")
    for (case, level), r in data.items():
        df = r["end_MHz"] - r["start_MHz"]
        dg = r["end_G_mS"] - r["start_G_mS"]
        check("linear residual", r["residual"], 1e-5)
        check("two roots (MHz)", r["Er_MHz"] + r["Ez_MHz"] + r["residual_MHz"] - df, 0.0001)
        check("two roots (mS)", r["Er_mS"] + r["Ez_mS"] - dg, 0.0001)
        eps_left = 1.0 if case == "flush" else 2.3
        eps_right = {"flush": 2.3, "eps20": 2.0}.get(case, 1.0)
        check("displacement ratio", r["Dr_ratio"] - r["Er_ratio"] * eps_right / eps_left, 1e-10)
        check("inverse tangent", r["inverse_MHz"] - r["linear_MHz"] * eps_left / eps_right, 1e-9)
        for end in ("start", "end"):
            check("root B (mS)", r[end + "_B_mS"], 1e-5)
            key = (
                ("bare" if case == "flush" else "sheet")
                if end == "start"
                else {"flush": "sheet", "feed1": "strip"}.get(case, case)
            )
            if key not in ("feed4", "tips1", "tips2"):
                check("Antsolve zero (MHz)", r[end + "_MHz"] - archive[key]["MHz"], 0.05)
                check("Antsolve zero (mS)", r[end + "_G_mS"] - archive[key]["G_zero_mS"], 0.01)
        if level == 2:
            old = data[case, 1]
            check("grid shift (MHz)", df - old["end_MHz"] + old["start_MHz"], 0.05)
            for col in ("Er_MHz", "Ez_MHz", "inner_MHz", "tips4_MHz"):
                check("grid component (MHz)", r[col] - old[col], 0.02)


def fixed():
    archive = {
        (r["case"], r["x"]): r
        for file in ("base", "curves", "screen")
        for r in rows("../delta/" + file)
    }
    data = {(r["case"], r["x"]): r for r in rows("shoulders")}
    cases = ("bare", "flush", "tips4", "tips8", "eps20", "film")
    if set(data) != {(c, x) for c in cases for x in (0.4, 0.42, 0.44, 0.46)}:
        raise ValueError("missing fixed-frequency controls")
    for (case, x), r in data.items():
        nominal = data["flush", x]
        key = ("sheet" if case == "flush" else case, x)
        check("linear residual", r["residual"], 1e-5)
        for axis in ("G", "B"):
            col = axis + "_mS"
            check(
                "fixed reaction (mS)",
                r[col] - nominal[col] - r["Er_d" + axis] - r["Ez_d" + axis],
                1e-5,
            )
            if case != "bare" or x >= 0.44:
                check("Antsolve shoulder (mS)", archive[key][col] - r[col], 0.01)
    tests = list(rows("slopes"))
    if {r["kind"] for r in tests} != {
        "frequency",
        "uniform",
        "local_feed1",
        "local_film",
        "local_tips4",
    }:
        raise ValueError("missing centred perturbation")
    for r in tests:
        check("linear residual", r["residual"], 1e-5)
        direct = complex(r["dG"], r["dB"])
        paired = complex(r["centred_G"], r["centred_B"])
        check("slope relative", direct / paired - 1, 0.001)


if __name__ == "__main__":
    path()
    shifts()
    fixed()
    for name, worst in LIMITS.items():
        print(f"{name:26} {worst:.6g}")
