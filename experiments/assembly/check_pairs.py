"""Audit pair comparisons and reconstruct the weakest power budgets using only Python."""

from math import hypot, isfinite, sqrt
from pathlib import Path
import json

from .metrics import difference_pct
from .wirecheck import audit
from .wirecheck.tables import HERE as REFERENCE, number, read

HERE = Path(__file__).resolve().parent / "predictions"
SCALES = {
    "I1": (1.0, 1e-6),
    "I2": (1.0, 1e-6),
    "dI1": (3.0, 1e-3),
    "dI2": (3.0, 1e-3),
    "F": (2.0, 1e-5),
    "accepted_w": (1.0, 1e-9),
    "radiated_w": (1.0, 1e-9),
}
HEAT = {
    "heat1_w": (1.0, 1e-9),
    "heat2_w": (1.0, 1e-9),
    "dheat1_wm": (3.0, 1e-6),
    "dheat2_wm": (3.0, 1e-6),
}
MODES = {"equal": 1, "opposite": -1, "mixed": -0.4 + 0.7j}
PARAMETERS = {
    "fine": (16, 4, 9, 12, 7),
    "axial": (12, 3, 9, 12, 7),
    "angular": (16, 4, 8, 12, 7),
    "quadrature": (16, 4, 9, 10, 6),
}


def require(condition, reason):
    if not condition:
        raise ValueError(reason)


def determinant(h):
    return (h[0][0] * h[1][1] - h[0][1] * h[1][0]).real


def minimum(h):
    return (h[0][0].real + h[1][1].real - hypot((h[0][0] - h[1][1]).real, 2 * abs(h[1][0]))) / 2


def array(fn):
    return [[fn(i, j) for j in range(2)] for i in range(2)]


def error(g, d):
    """Largest absolute generalized eigenvalue for two Hermitian forms."""
    require(minimum(g) > 0, "power must be positive at every port combination")
    a = determinant(g)
    b = (g[0][0] * d[1][1] + g[1][1] * d[0][0] - g[0][1] * d[1][0] - g[1][0] * d[0][1]).real
    return (abs(b) + sqrt(max(0.0, b * b - 4 * a * determinant(d)))) / (2 * a)


def forms(data, drives=None):
    def unpack(packed):
        require(len(packed) == 2 and all(len(row) == 2 for row in packed), "port matrix size")
        return array(lambda i, j: complex(*packed[i][j]))

    y = unpack(data["Y"])
    g = array(lambda i, j: (y[i][j] + y[j][i].conjugate()) / 2)
    r, r0 = map(unpack, (data["R"], data["R_low"]))
    heat = list(map(unpack, data["heat"]))
    low = list(map(unpack, data["heat_low"]))
    require(len(heat) == len(low) == 2, "expect two conductor heat matrices")
    for h in (g, r, r0, *heat, *low):
        for i in range(2):
            for j in range(2):
                require(abs(h[i][j] - h[j][i].conjugate()) < 1.0e-15, "non-Hermitian power")
        require(minimum(h) > -2e-13, "non-passive form")
    require(minimum(g) > 2e-13, "unresolved weakest mode")
    require(abs(y[0][1] - y[1][0]) < 1e-9 * abs(y[0][0]), "nonreciprocal ports")
    for h, h0 in zip(heat, low, strict=True):
        change = array(lambda i, j: h[i][j] - h0[i][j])
        floor = array(lambda i, j: h[i][j] + 2.0e-9 * (i == j))
        require(error(floor, change) < 0.0025, "heat quadrature")
    require(error(g, array(lambda i, j: r[i][j] - r0[i][j])) < 0.0005, "sphere quadrature")

    def worst(drop):
        d = array(
            lambda i, j: (i == j or not drop) * r[i][j] + sum(h[i][j] for h in heat) - g[i][j]
        )
        return error(g, d)

    balance, omitted = worst(False), worst(True)
    require(balance < 0.001 < omitted, "all-drive power or interference control")
    require(
        abs(balance - data["balance"]) < 1e-8 and abs(omitted / data["incoherent"] - 1) < 1e-8,
        "inconsistent extrema",
    )

    def apply(h, v):
        return [row[0] * v[0] + row[1] * v[1] for row in h]

    def watts(h, v):
        return sum(x.conjugate() * i for x, i in zip(v, apply(h, v), strict=True)).real / 2

    if drives is not None:
        for mode, row in drives.items():
            v = (1, MODES[mode])
            for i, value in enumerate(apply(y, v), 1):
                require(abs(value - row[f"I{i}"]) < 1e-9 * abs(value), "terminal currents")
            feed = row["accepted_w"]
            require(abs(watts(r, v) - row["radiated_w"]) < 0.001 * feed, "coherent radiation")
            for i, h in enumerate(heat, 1):
                value = row[f"heat{i}_w"]
                require(abs(watts(h, v) - value) < 0.01 * max(value, 1e-9), "conductor heating")

    for name in ("weak", "mixture"):
        row = data[name]
        v = [complex(*z) for z in row["voltage"]]
        if name == "weak":
            require(abs(hypot(*map(abs, v)) - 1) < 1.0e-12, "weak mode norm")
            require(abs(2 * watts(g, v) / minimum(g) - 1) < 1.0e-8, "drive missed the minimum")
        else:
            require(v == [1, MODES["mixed"]], "wrong mixed drive")
        for i, measured in zip(apply(y, v), row["current_A"], strict=True):
            require(abs(i - complex(*measured)) < 1e-9 * abs(i), "unit-drive reconstruction")
        accepted = watts(g, v)
        require(abs(accepted - row["accepted_W"]) < 1e-9 * accepted, "accepted work")
        require(abs(watts(r, v) - row["radiated_W"]) < 0.001 * accepted, "radiation")
        for h, value in zip(heat, row["heat_W"], strict=True):
            require(abs(watts(h, v) - value) < 0.01 * max(value, 1e-9), "direct heating")
        require(
            abs(accepted - row["radiated_W"] - sum(row["heat_W"])) < 0.001 * accepted,
            "direct balance",
        )
    return balance, omitted


def quantities(row):
    out = {k: number(row, k) for k in ("I1", "I2", "dI1", "dI2")}
    out["F"] = number(row, "Fp"), number(row, "Fq")
    for key in ("accepted_w", "radiated_w", *HEAT):
        if key in row:
            out[key] = float(row[key])
    return out


def records(name):
    case = "reserved" if name == "reservedpair" else name
    data = {}
    for label, expected in PARAMETERS.items():
        rows = read(HERE / f"{name}-{label}.csv")
        seen = {}
        for row in rows:
            require(row["case"] == case and row["grid"] == label, "case mismatch")
            require(
                float(row["spacing_m"]) == (0.00234 if case == "reserved" else 0.0022), "spacing"
            )
            params = tuple(
                int(row[k]) for k in ("arm", "drive_panels", "angular", "order", "mutual")
            )
            require(params == expected, "unexpected grid")
            mode = row["drive"]
            values = quantities(row)
            require(
                all(
                    isfinite(float(x)) for k, x in row.items() if k not in ("case", "grid", "drive")
                ),
                "nonfinite observation",
            )
            accepted = 0.5 * (values["I1"] + complex(MODES[mode]).conjugate() * values["I2"]).real
            require(accepted > 0 and abs(values["accepted_w"] / accepted - 1) < 1e-9, "feed work")
            loss = values["heat1_w"] + values["heat2_w"]
            for i in (1, 2):
                heat = values[f"heat{i}_w"]
                require((heat > 0 if case == "copper" else heat == 0), "wrong conductor loss")
            imbalance = (loss + values["radiated_w"]) / accepted - 1
            require(
                abs(imbalance - float(row["imbalance"])) < 1e-9 and abs(imbalance) < 0.001, "power"
            )
            require(0 <= float(row["residual"]) < 1.0e-8, "residual")
            seen[mode] = values
        require(len(rows) == len(seen) == 3, "missing or duplicate drive")
        for key in ("I1", "I2", "dI1", "dI2"):
            v = MODES["mixed"]
            prediction = ((1 + v) * seen["equal"][key] + (1 - v) * seen["opposite"][key]) / 2
            require(
                abs(prediction - seen["mixed"][key]) < 1.0e-8 * abs(prediction), "superposition"
            )
        data[label] = seen
    return data


def report(name):
    data = records(name)
    balance, omitted = forms(json.loads((HERE / f"{name}-fine.json").read_text()), data["fine"])
    reference = {}
    if name != "copper":
        reserved = name == "reservedpair"
        require(
            all(x["status"] == "resolved" for x in audit.pair_report(reserved=reserved)),
            "reference unresolved",
        )
        case = "reserved" if reserved else "control"
        reference = {
            r["drive"]: quantities(r)
            for r in read(REFERENCE / f"pair-{case}.csv")
            if r["grid"] == "fine"
        }
    result = []
    for mode, values in data["fine"].items():
        for key, (limit, floor) in (SCALES | (HEAT if name == "copper" else {})).items():
            fine = values[key]
            scale = reference.get(mode, values)[key]

            errors = {
                lab: difference_pct(d[mode][key], fine, scale, floor)
                for lab, d in data.items()
                if lab != "fine"
            }
            passed = max(errors.values()) < limit / 2
            relative = None
            if mode in reference:
                relative = difference_pct(fine, scale, scale, floor)
                passed = passed and relative < limit
            result.append(
                dict(
                    case=name,
                    mode=mode,
                    quantity=key,
                    **errors,
                    reference=relative,
                    limit=limit,
                    passed=passed,
                )
            )
    return result, balance, omitted


def run(name):
    results, maximum, dropped = report(name)
    check = [r["reference"] for r in results if r["reference"] is not None]
    worst = max(max(r[k] for k in PARAMETERS if k != "fine") for r in results)
    print(
        name,
        f"all drives {maximum:.3g}, no interference {dropped:.3f}, largest mesh change {worst:.4g}%",
        f"largest reference difference {max(check):.4g}%"
        if check
        else "internal power and refinement only",
    )
    failed = [r for r in results if not r["passed"]]
    if failed:
        raise AssertionError(failed)


if __name__ == "__main__":
    for name in ("control", "copper", "reservedpair"):
        run(name)
