"""Reconcile NEC2DX, Antsolve and published measurements without running any solver."""

import cmath
import json
from itertools import pairwise
import math
from statistics import mean, median

from experiments.lab.bench import check as bench
from ..yagi.sector import measurements
from .native import HERE, ROOT, rows

DATA = HERE.parent
MESHES = ("original", "graded", "equal")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def table(path, *keys, **where):
    index = {}
    for row in rows(path):
        if any(row[name] != value for name, value in where.items()):
            continue
        key = tuple(row[k] for k in keys)
        require(key not in index, (path, key))
        index[key] = row
    require(index, (path, where))
    return index


def same_keys(a, b):
    require(a.keys() == b.keys(), a.keys() ^ b.keys())


def value(row, first, second):
    z = complex(float(row[first]), float(row[second]))
    require(cmath.isfinite(z), row)
    return z


def ohms(row):
    return value(row, "R_ohm", "X_ohm")


def mae(data, truth):
    same_keys(data, truth)
    return mean(abs(data[k] - truth[k]) for k in truth)


def line_observations():
    figures = json.loads((bench.HERE / "trace.json").read_text())
    return bench.compare(bench.predictions(), figures)


def line_sensitivity(observations, left, right, name):
    """Bound the *paired* difference in squared errors, sharing each reading."""
    advantage = allowance = 0.0
    for r in observations:
        k = r["station"]
        g = bench.reflection(r["observed"])
        radius = bench.bound(r["G"], r["B"], bench.YC)
        advantage += abs(left[k] - g) ** 2 - abs(right[k] - g) ** 2
        # The same perturbation of g occurs in both errors. Its square cancels.
        allowance += 2 * radius * abs(left[k] - right[k])
    print(
        f"Line {name} sum of squares improvement {advantage:.5f} ± {allowance:.5f} from plot reading"
    )
    require(advantage > allowance, f"trace reading can reverse {name}")


def feeder():
    observations = line_observations()
    target = {r["station"]: bench.reflection(r["observed"]) for r in observations}
    primary = {}
    require(len(rows(HERE / "feeder.csv")) == 45, "line cases")
    for n in ("36", "24", "45"):
        for solver in ("dx", "ek", "default"):
            data = table(HERE / "feeder.csv", "beta_h", leg=n, solver=solver)
            g = {float(k): value(r, "gamma_re", "gamma_im") for (k,), r in data.items()}
            same_keys(g, target)
            if n == "36":
                primary[solver] = g
            diff = [abs(g[k] - target[k]) for k in target]
            residual, movement = (
                max(float(r[key]) for r in data.values())
                for key in ("residual", "window_change")
            )
            print(
                f"Line {n} {solver} RMS / peak / fit / window "
                f"{math.sqrt(mean(x * x for x in diff)):.4f} {max(diff):.4f} "
                f"{residual:.4f} {movement:.4f}"
            )
    line_sensitivity(observations, primary["dx"], primary["default"], "wire method")
    tubes = {r["station"]: bench.reflection(r["predicted"]) for r in observations}
    line_sensitivity(observations, primary["default"], tubes, "wire to tube")


def medium():
    """All controls use a common half-space. The originals also live in two earlier studies."""
    vertical = table(DATA / "radials/results.csv", "height_in", case="nominal")
    ref = table(DATA / "liquid/measurements.csv", "MHz", "liquid")
    require(len(rows(HERE / "medium.csv")) == 63, "environmental controls")
    for medium, historical, current, truth in [
        (
            "vertical",
            table(HERE / "radials.csv", "height_in"),
            vertical,
            {k: value(r, "read_R_ohm", "read_X_ohm") for k, r in vertical.items()},
        ),
        (
            "liquid",
            table(HERE / "liquid.csv", "MHz", "liquid"),
            table(DATA / "liquid/uncovered.csv", "MHz", "liquid", refine="1"),
            {k: ohms(r) for k, r in ref.items()},
        ),
    ]:
        original = {}
        for mesh in MESHES:
            for solver in ("dx", "ek", "default"):
                if mesh == "original" and solver != "ek":
                    selected = historical if solver == "dx" else current
                else:
                    controls = table(
                        HERE / "medium.csv",
                        "case",
                        medium=medium,
                        mesh=mesh,
                        solver=solver,
                    )
                    selected = {tuple(k.split("-")): r for (k,), r in controls.items()}
                data = {k: ohms(r) for k, r in selected.items()}
                err = mae(data, truth)
                if mesh == "original":
                    original[solver] = data
                movement = max(abs(z - original[solver][k]) for k, z in data.items())
                if medium == "vertical":
                    shift = f"ΔZ {data['48',] - data['6',]:+.2f}"
                else:
                    delta = [
                        abs(
                            (data[f, "body"] - data[f, "head"])
                            - (truth[f, "body"] - truth[f, "head"])
                        )
                        for f in ("835", "900", "2450")
                    ]
                    shift = "ΔZ errors " + " ".join(f"{x:.2f}" for x in delta)
                print(
                    f"{medium} {mesh} {solver} {err:.3f} Ω, max move {movement:.3f}, {shift}"
                )


def site_data():
    keys = ("mhz", "pol", "separation_m")
    baseline = table(DATA / "nbs/scan.csv", *keys)
    transfer = table(HERE / "transfer.csv", *keys)
    same_keys(transfer, baseline)
    truth = {k: float(row["measured_db"]) for k, row in baseline.items()}
    paths = {
        ("dx", "original"): HERE / "site.csv",
        ("default", "original"): DATA / "nbs/scan.csv",
    }
    runs = {}
    for mesh in MESHES:
        for solver in ("dx", "ek", "default"):
            if mesh == "equal" and solver == "ek":
                continue
            path = paths.get((solver, mesh), HERE / f"{solver}-{mesh}.csv")
            data = table(path, *keys)
            same_keys(data, truth)
            for k, r in data.items():
                a, b = (200, 600) if k[-1] == "30" else (100, 400)
                require(a <= int(r["rx_cm"]) <= b and int(r["samples"]) == b - a + 1, r)
                require(0 < float(r["loss_db"]) < 100, r)
                if (solver, mesh) == ("dx", "original"):
                    require(all(transfer[k][name] == v for name, v in r.items()), k)
                    require(
                        abs(float(transfer[k]["via_Y_db"]) - float(r["loss_db"]))
                        < 0.00023,
                        k,
                    )
            runs[solver, mesh] = {k: float(r["loss_db"]) for k, r in data.items()}
    return truth, runs


def site():
    truth, runs = site_data()
    for (solver, mesh), data in runs.items():
        errors = {k: abs(v - truth[k]) for k, v in data.items()}
        h, v = (mean(e for (_, p, _), e in errors.items() if p == pol) for pol in "hv")
        movement = [abs(v - runs[solver, "original"][k]) for k, v in data.items()]
        print(
            f"NBS {solver} {mesh} MAE / max / H / V {mae(data, truth):.3f} "
            f"{max(errors.values()):.3f} {h:.3f} {v:.3f}, "
            f"{sum(e <= 1.47 for e in errors.values())}/36, "
            f"movement avg / max {mean(movement):.4f} {max(movement):.4f} dB"
        )


def dipole():
    obs = table(DATA / "dipole/measured.csv", "MHz")
    native = table(HERE / "hertel.csv", "MHz")
    default = table(DATA / "dipole/predicted.csv", "MHz", pins="1", factor="1")
    freq = [(str(i),) for i in range(500, 3751, 50)]
    require(sorted(obs, key=lambda x: int(x[0])) == freq, "Hertel frequencies")
    for name, data in [("Measured", obs), ("NEC2DX", native), ("Antsolve", default)]:
        same_keys(data, obs)
        errors, gains, zeros = [], [], []
        for k in freq:
            r = data[k]
            errors.append(abs(ohms(r) - ohms(obs[k])))
            gain = (
                10 ** (float(r["G_y_dBi"]) / 10)
                if name == "NEC2DX"
                else float(r["G_y" if name == "Antsolve" else "G"])
            )
            gains.append(abs(gain - float(obs[k]["G"])))
        for a, b in pairwise(freq):
            x, y = ohms(data[a]).imag, ohms(data[b]).imag
            if x <= 0 < y:
                zeros.append(float(a[0]) - 50 * x / (y - x))
        require(len(zeros) == 2, name)
        print(
            f"Hertel {name} zeros {zeros[0]:.2f}, {zeros[1]:.2f} MHz, "
            f"mean / median |ΔZ| {mean(errors):.2f} / {median(errors):.2f} Ω, "
            f"linear gain MAE {mean(gains):.5f}"
        )


def yagi():
    evidence = ROOT / "compatibility/validation/evidence/nbs.csv"
    hist = table(evidence, "elements", scenario="nominal", solver="nec2")
    default = table(evidence, "elements", scenario="nominal", solver="default")
    native = table(HERE / "yagi.csv", "elements")
    for data in (hist, default):
        same_keys(data, native)
    target = {key: float(r["NBS_dBd"]) for key, r in hist.items()}
    require(len(target) == 6, "Yagi gains")
    for key, r in native.items():
        for label, other in (
            ("relative_dB", "relative_dBd"),
            ("front_back_dB", "front_back_db"),
        ):
            val = hist[key][other]
            if val:
                require(abs(float(val) - float(r[label])) <= 0.01001, key)
    for name, data in [("NEC2", hist), ("Antsolve", default)]:
        gain = {key: float(r["relative_dBd"]) for key, r in data.items()}
        require(sorted(gain, key=gain.get) == sorted(target, key=target.get), name)
        fb = [float(data[n,]["front_back_db"]) for n in ("3", "5")]
        print(
            f"Yagi {name} forward MAE {mae(gain, target):.4f} dB, F/B {fb[0]:.2f} {fb[1]:.2f}"
        )
    cuts = table(DATA / "yagi/sector.csv", "elements", "plane")
    for plane in ("E", "H"):
        ref = {(str(n),): min(side) for (n, p), side in measurements() if p == plane}
        dx = {k: float(r[f"{plane}_dB"]) for k, r in native.items()}
        other = {
            (n,): float(r["rejection_dB"]) for (n, p), r in cuts.items() if p == plane
        }
        print(f"Yagi rear {plane} MAE {mae(dx, ref):.2f} {mae(other, ref):.2f} dB")


def tube_series():
    result = {}
    for order in range(4):
        if order < 2:
            data = table(HERE / "tube.csv", "beta_h", order=str(order))
        else:
            data = table(
                bench.HERE / "predictions.csv",
                "beta_h",
                trial="angular" if order == 2 else "nominal",
            )
        gamma = {}
        for (station,), r in data.items():
            gamma[float(station)] = value(r, "gamma_re", "gamma_im")
            require(
                abs(bench.reflection(value(r, "G_mS", "B_mS")) - gamma[float(station)])
                < 1e-12,
                r,
            )
            require(int(r["panels"]) == 98 and 0 <= float(r["fit_error"]) < 0.02, r)
            require(abs(float(r["radiated_W"]) / float(r["accepted_W"]) - 1) < 0.001, r)
        require(set(gamma) == set(bench.STATIONS), "arm stations")
        result[order] = gamma
    return result


def tube_errors():
    truth = {r["station"]: bench.reflection(r["observed"]) for r in line_observations()}
    return {
        order: {k: abs(gamma[k] - truth[k]) for k in truth}
        for order, gamma in tube_series().items()
    }


def tubes():
    gamma = tube_series()
    line_sensitivity(line_observations(), gamma[0], gamma[3], "angular modes")
    series = tube_errors()
    for order, errors in series.items():
        rms = math.sqrt(mean(x * x for x in errors.values()))
        print(
            f"Tubes m={order} RMS {rms:.5f}, errors "
            + " ".join(f"{e:.4f}" for e in errors.values())
        )
    require(sum(e > bench.TOLERANCE for e in series[3].values()) == 4, "line target")


def box_data():
    keys = ("position", "frequency_mhz")
    approx = table(ROOT / "compatibility/validation/evidence/box.csv", *keys)
    truth = {k: value(r, "G_mS_approx", "B_mS_approx") for k, r in approx.items()}
    native = {
        k: value(r, "G_mS", "B_mS")
        for k, r in table(HERE / "box-native.csv", *keys).items()
    }
    same_keys(truth, native)
    require(len(truth) == 16, "box cases")
    previous = ROOT / "experiments/solvers/validation/evidence/cube.csv"
    current = ROOT / "experiments/solvers/default/evidence/box.csv"
    variants = {}
    for top in ("11", "21"):
        for segments, width in (("8", "7.5"), ("16", "7.5"), ("16", "3.75")):
            group = {}
            for name, path in (("nec2", previous), ("default", current)):
                subset = table(
                    path, *keys, solver=name, top=top, segments=segments, drive_mm=width
                )
                same_keys(subset, truth)
                group[name] = {k: value(r, "G_mS", "B_mS") for k, r in subset.items()}
                for k, r in subset.items():
                    z = group[name][k]
                    require(
                        abs(z - truth[k] - value(r, "G_error_mS", "B_error_mS")) < 1e-7,
                        k,
                    )
                    if name == "nec2" and top == "11" and segments == "8":
                        require(cmath.isclose(z, native[k], rel_tol=1e-5), k)
            variants[top, segments, width] = group
    return truth, native, variants


def box():
    truth, native, variants = box_data()
    for key, group in variants.items():
        for name, data in group.items():
            if key == ("11", "8", "7.5") and name == "nec2":
                data = native
            center, corner = (
                mean(abs(data[k] - truth[k]) for k in truth if k[0] == pos)
                for pos in ("center", "corner")
            )
            print(
                f"Box {' '.join(key)} {name} center / corner {center:.2f} {corner:.2f}, "
                f"all {mae(data, truth):.2f} mS"
            )
    cases = rows(ROOT / "experiments/solvers/default/evidence/box-power.csv")
    ratio = [float(r["ratio_72"]) for r in cases if r["position"] != "bare"]
    require(len(ratio) == 12, "box power")
    print(f"Box power {min(ratio) - 1:.2%} to {max(ratio) - 1:.2%} excess")


def check():
    yagi()
    site()
    dipole()
    box()
    medium()
    feeder()
    tubes()


if __name__ == "__main__":
    check()
