"""Audit the saved comparisons using only the standard library and no network.

This checks attribution to rows, units, sampling and reported summaries. It does
not rerun solvers, open holdout data or define empirical acceptance thresholds.
"""

import csv
from collections import defaultdict
from math import log10
from pathlib import Path
from statistics import mean, median

from .loop.read import landmark, read
from .loop.components import EXTRA
from .loop.width import report
from .monopole.broadband import FREQUENCIES, target_level
from .expanded.figures import render as expanded_figures
from .expanded.report import check as expanded
from .paired.dataset import check as dataset
from .paired.figures import render as paired_figures
from .paired.report import check as paired
from .yagi.figure import check as yagi
from .yagi.sector import check as rear_sector

HERE = Path(__file__).resolve().parent


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rows(name, count=None):
    with (HERE / name).open() as f:
        data = list(csv.DictReader(f))
    if count is not None:
        require(len(data) == count, name)
    require(all(None not in row and None not in row.values() for row in data), name)
    return data


def group(data, *keys):
    out = defaultdict(list)
    for row in data:
        out[tuple(row[k] for k in keys)].append(row)
    return out


def ohms(row, prefix=""):
    return complex(float(row[prefix + "R_ohm"]), float(row[prefix + "X_ohm"]))


def nbs():
    records = rows("nbs/site.csv", 10)
    obs = {
        (r["mhz"], p, str(d)): float(r[f"{p}_{d}m_db"])
        for r in records
        for p in "hv"
        for d in (3, 10, 30)
        if r[f"{p}_{d}m_db"]
    }
    require(len(obs) == 57, "NBS observation count")
    data = rows("nbs/scan.csv", 36)
    probes = rows("nbs/probe.csv", 36)
    errors = {"h": [], "v": []}
    eligible = {
        r["mhz"]
        for r in records
        if r["half_length_mm"] and r["base_radius_mm"] == r["tip_radius_mm"]
    }
    expected = {k for k in obs if k[0] in eligible}
    for row, probe in zip(data, probes, strict=True):
        key = row["mhz"], row["pol"], row["separation_m"]
        expected.remove(key)
        require(float(row["measured_db"]) == obs[key], key)
        lo, hi = (200, 600) if key[-1] == "30" else (100, 400)
        require(
            lo <= int(row["rx_cm"]) <= hi and int(row["samples"]) == hi - lo + 1, key
        )
        require(
            all(
                row[k] == probe[k]
                for k in ("mhz", "pol", "separation_m", "rx_cm", "loss_db")
            ),
            key,
        )
        err = float(row["loss_db"]) - obs[key]
        require(abs(err - float(row["error_db"])) < 1.1e-6, key)
        errors[row["pol"]].append(abs(err))
    require(not expected, "missing NBS case")
    h, v = errors.values()
    count = sum(z <= 1.47 for z in h + v)
    samples = sum(int(r["samples"]) for r in data)
    print(
        f"NBS {samples} heights, {count}/36 inside ±1.47 dB, mean absolute H/V {mean(h):.3f}/{mean(v):.3f} dB"
    )


def dipole():
    def zero(series):
        for a, b in zip(series, series[1:]):
            x, y = ohms(a).imag, ohms(b).imag
            if x <= 0 < y:
                return float(a["MHz"]) - 50 * x / (y - x)
        raise ValueError("dipole has no crossing")

    measured = rows("dipole/measured.csv", 66)
    curves = group(rows("dipole/predicted.csv", 198), "pins", "factor")
    base = curves[("1", "1")]
    require(set(curves) == {("1", "1"), ("1", "2"), ("0", "1")}, "dipole model set")
    for series in [measured, *curves.values()]:
        require(
            [int(r["MHz"]) for r in series] == list(range(500, 3751, 50)),
            "dipole frequencies",
        )
    for series in curves.values():
        for r in series:
            z = ohms(r)
            predicted = float(r["G_y"]) * (1 - abs((z - 100) / (z + 100)) ** 2)
            require(abs(float(r["Gr_y"]) - predicted) < 1e-10, "gain normalization")
    err = median(
        abs(float(a["Gr"]) - float(b["Gr_pair"]))
        for a, b in zip(measured, base, strict=True)
    )
    print(
        f"Dipole X zeros {zero(measured):.3f} measured, {zero(base):.3f} modeled MHz, median pair Gr error {err:.5f}"
    )


def loop():
    measured = read()
    trials = group(rows("loop/solves.csv"), "load", "mesh")
    spans = group(rows("loop/spans.csv"), "load", "span_mm")
    require(len(trials) == 8 and len(spans) == 2, "loop trials")
    for data in [*trials.values(), *spans.values()]:
        require(
            len(data) >= 3 and float(data[0]["B_mS"]) > 0 > float(data[1]["B_mS"]),
            "loop bracket",
        )
        lo, hi = [float(row["perimeter_over_wavelength"]) for row in data[:2]]
        require(
            all(lo < float(r["perimeter_over_wavelength"]) < hi for r in data[2:]),
            "loop trial outside bracket",
        )
    for path, source, loads in (
        ("samples", measured, ["empty", "ptfe", "high"]),
        ("side_samples", read("flanks.csv"), ["high"]),
    ):
        expected = [
            (key, c, x, v)
            for key in loads
            for c in ("G", "B")
            for x, v in source[key][c]
        ]
        for row, (key, c, x, v) in zip(rows(f"loop/{path}.csv"), expected, strict=True):
            require((row["load"], row["plot"]) == (key, c), "loop plot")
            require(
                abs(float(row["perimeter_over_wavelength"]) - x) < 1e-10
                and abs(float(row["read_mS"]) - v) < 1e-10,
                "marker registration",
            )

    def estimate(load, mesh):
        return float(trials[load, mesh][-1]["perimeter_over_wavelength"])

    m = landmark(measured["high"]) / landmark(measured["empty"]) - 1
    p = estimate("high", "fine") / estimate("empty", "medium") - 1
    print(f"HiK loop shift {m:+.2%} measured, {p:+.2%} modeled")
    added = rows("loop/components.csv", len(EXTRA))
    require(
        tuple(float(r["perimeter_over_wavelength"]) for r in added) == EXTRA,
        "loop frequency controls",
    )
    for r in added:
        z = 1000 / complex(float(r["G_mS"]), float(r["B_mS"]))
        require(z.real > 0, "loop admittance")
    report()


def ground():
    trials = group(rows("radials/results.csv", 18), "case")
    require(len(trials) == 6, "radial trials")
    main = trials[("nominal",)]
    for seq in trials.values():
        require([r["height_in"] for r in seq] == ["6", "12", "48"], "heights")
        require(
            all(
                ohms(a, "read_") == ohms(b, "read_")
                for a, b in zip(seq, main, strict=True)
            ),
            "field data",
        )
    m = ohms(main[-1], "read_") - ohms(main[0], "read_")
    p = ohms(main[-1]) - ohms(main[0])
    print(f"Radials 6 to 48 in {m:.2f} measured, {p:.2f} modeled ohm")


def liquids():
    measured = rows("liquid/measurements.csv", 6)
    bare = rows("liquid/uncovered.csv", 12)
    film = rows("liquid/tank.csv", 72)
    controls = rows("liquid/sensitivity.csv", 36)
    keys = [(f, liquid) for f in ("835", "900", "2450") for liquid in ("head", "body")]
    require([(r["MHz"], r["liquid"]) for r in measured] == keys, "calibration order")
    for r in measured:
        for prefix, tol in [("", 0.01), ("annual_", 0.15)]:
            z = ohms(r, prefix)
            db = 20 * log10(abs((z - 50) / (z + 50)))
            require(
                abs(db - float(r[prefix + "s11_dB"])) <= tol, "instrument R, X and S11"
            )
    for data, count, names in [
        (bare, 2, ("refine",)),
        (film, 12, ("level", "wall_mm", "shift_mm", "drive_mm")),
        (controls, 6, ("vary", "percent")),
    ]:
        g = group(data, *names)
        require(len(g) == count, "liquid variants")
        for trials in g.values():
            require([(r["MHz"], r["liquid"]) for r in trials] == keys, "missing liquid")
            require(
                all(
                    ohms(r).real > 0 and abs(float(r.get("balance", 0))) < 1e-6
                    for r in trials
                ),
                "dipole flux",
            )

    def delta(series):
        return [b - a for a, b in zip(series[::2], series[1::2], strict=True)]

    def largest(a, b):
        return max(abs(x - y) for x, y in zip(a, b, strict=True))

    actual = [ohms(r) for r in measured]
    default = [ohms(r) for r in bare if r["refine"] == "2"]
    results = group(film, "level", "wall_mm", "shift_mm", "drive_mm")

    def reference(level="2", wall="2"):
        return [ohms(r) for r in results[level, wall, "0", "2"]]

    liquid = reference(wall="0")
    tank = reference()
    print(
        f"Six dipole impedances, largest Antsolve vs independent half-space difference {largest(default, liquid):.4f} ohm"
    )
    print(
        f"Shell effect on Z up to {largest(tank, liquid):.3f} ohm, on the paired change up to {largest(delta(tank), delta(liquid)):.3f} ohm"
    )
    print(
        f"With shell, largest paired change error {largest(delta(tank), delta(actual)):.3f} ohm"
    )
    for change in ("length", "permittivity", "conductivity"):
        data = group([r for r in controls if r["vary"] == change], "percent")
        step = "2" if change == "length" else "6"
        require(set(data) == {(step,), ("-" + step,)}, "liquid control settings")
        variants = [[ohms(r) for r in group_] for group_ in data.values()]
        nominal = reference("1")
        shift = max(largest(series, nominal) for series in variants)
        pair = max(largest(delta(series), delta(nominal)) for series in variants)
        print(
            f"  Shared {change} change, largest Z shift {shift:.3f}, paired shift {pair:.3f} ohm"
        )
        if change != "length":
            opposite = max(
                largest(
                    [b - h for h, b in zip(head[::2], body[1::2], strict=True)],
                    delta(nominal),
                )
                for head, body in (variants, variants[::-1])
            )
            print(
                f"  Opposite {change} changes, largest paired shift {opposite:.3f} ohm"
            )


def disks():
    reserve = rows("monopole/reserve.csv", 14)
    sets = group(rows("monopole/predictions.csv", 56), "OSF_id")
    require(
        len(sets) == 14 and len({r["sha256"] for r in reserve}) == 14, "reserved data"
    )
    for record in reserve:
        trials = sets[record["OSF_id"],]
        f = float(record["table_MHz"])
        require(
            {(float(r["MHz"]), int(r["level"]), float(r["pin_mm"])) for r in trials}
            == {
                (f, 1, 0.625),
                (f, 2, 0.625),
                (f, 1, float(record["radius_mm"])),
                (float(record["filename_MHz"]), 1, 0.625),
            },
            "reserved controls",
        )
        for r in trials:
            z = ohms(r)
            gamma = complex(float(r["real_S11"]), float(r["imag_S11"]))
            require(
                abs(gamma - (z - 50) / (z + 50)) < 1e-12
                and abs(abs(gamma) - float(r["abs_S11"])) < 1e-12,
                "disk S11",
            )
    grid = rows("monopole/broadband.csv", 3 * len(FREQUENCIES))
    require(
        {
            (
                int(r["Hz"]),
                int(r["level"]) - target_level(int(r["Hz"])),
                float(r["pin_mm"]),
            )
            for r in grid
        }
        == {
            (f, j, p) for f in FREQUENCIES for j, p in [(-1, 1.0), (0, 1.0), (0, 1.25)]
        },
        "broadband controls",
    )
    print(
        f"Monopoles {len(grid)} broadband computations, {len(sets)} reserved predictions with three controls each"
    )


def york():
    measured = rows("york/table.csv", 12)
    cases = group(rows("york/predictions.csv", 96), "case")
    require(len(cases) == 8, "York controls")
    for (name,), data in cases.items():
        err = []
        for a, b in zip(measured, data, strict=True):
            require(
                a["height_mm"] == b["height_mm"] and float(a["MHz"]) == float(b["MHz"]),
                "York geometry",
            )
            err.append(abs(float(a["measured_image_R_ohm"]) - ohms(b, "image_").real))
        if name in ("infinite", "area"):
            print(
                f"York {name} mean absolute R error {mean(err):.2f} ohm, longest four {mean(err[-4:]):.2f}"
            )


def lines():
    bars = rows("cutback/bars.csv", 30)
    ref = rows("cutback/reference.csv", 30)
    errors = []
    for b, r in zip(bars, ref, strict=True):
        require((b["GHz"], b["wire"]) == (r["GHz"], r["wire"]), "line observations")
        require(
            float(r["n_real"]) > 1
            and float(r["n_imag"]) < 0
            and float(b["plotted_sd"]) > 0,
            "wave branch",
        )
        errors.append(float(r["n_real"]) - float(b["phase_index"]))
    require([r["wire"] for r in ref] == ["bare"] * 15 + ["pvc"] * 15, "pair order")
    diffs = [q - p for p, q in zip(errors[:15], errors[15:], strict=True)]
    print(f"Cutback mean absolute difference of shifts {mean(map(abs, diffs)):.5f}")
    files = rows("modes/files.csv", 15)
    require(
        len({r["uuid"] for r in files}) == 15
        and len({r["sha256"] for r in files}) == 15,
        "Cambridge files",
    )
    print("Cambridge 15 source records. Use modes.replay for the measurement check.")


if __name__ == "__main__":
    for run in (
        yagi,
        rear_sector,
        nbs,
        dipole,
        loop,
        ground,
        liquids,
        disks,
        york,
        lines,
        paired,
        dataset,
        paired_figures,
        expanded,
        expanded_figures,
    ):
        run()
    print("Saved comparison checks passed.")
