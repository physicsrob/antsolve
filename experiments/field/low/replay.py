"""Check saved controls and show fixed-mesh changes. Standard library only."""

from argparse import ArgumentParser
import json
from math import isfinite
from pathlib import Path

from ..wall.control import ETA, FREQ, reference

HERE = Path(__file__).parent
FREQUENCIES = [FREQ, FREQ / 10, FREQ / 100]


def read(filename):
    data = json.loads((HERE / filename).read_text())

    def check(obj):
        if isinstance(obj, dict):
            for value in obj.values():
                check(value)
        elif isinstance(obj, list):
            for value in obj:
                check(value)
        elif not isinstance(obj, str):
            assert isfinite(obj)

    check(data)
    return data


def z(row, key):
    return complex(*row[key])


def controls():
    checks = read("verify.json")
    assert len(checks) == 8
    for key in ("QR", "gauge", "projected", "reciprocity", "work"):
        peak = max(entry[key] for entry in checks)
        print(f"{key} max {peak:.3g} ohm")
        assert peak < 1e-9
    for name in ("thin_box", "tetrahedron"):
        errors = []
        for order in (8, 16):
            cases = [e for e in checks if e["body"] == name and e["order"] == order]
            assert {tuple(e["epsilon"]) for e in cases} == {(1, 0), (4, -0.2)}
            if name == "tetrahedron":
                errors.append(max(e["after"] + e["weak"] for e in cases))
            else:
                errors.append(max(e["after"] / e["weak"] for e in cases))
        print(f"{name} upper errors {errors[0]:.3g} {errors[1]:.3g}")
        assert errors[0] < 1e-4 and errors[1] < 1e-7

    rows = read("pilot.json")
    assert len(rows) == 6
    fixed = [e for e in rows if e["corrected"]]
    assert [e["hz"] for e in fixed] == FREQUENCIES
    for a, b in zip(fixed, fixed[1:]):
        assert abs(a["magnetic"] / b["magnetic"] - 100) < 1
    topology = read("topology.json")
    assert [r["order"] for r in topology] == [8, 16]
    for row in topology:
        assert row["divergence_free_dimensions"] - row["vertex_dimensions"] == 2
        assert row["vertex_corrected"] < 1e-9 and row["changed_periods"] < 1e-10
        cross = row["periods"][0][1]
        assert abs(cross / (ETA / 2) - 1) < 1e-3
        print(
            f"torus q{row['order']} local/global {row['mixed']:.4g} ohm, "
            f"global/global {cross:.6f} ohm, change {row['changed_periods']:.3g} ohm"
        )
    return rows


def scores(hz, result):
    s, t, h = reference(hz)
    return [
        abs(z(result, "air") / s),
        abs(z(result, "material") / s - 1),
        abs(z(result, "mixed") / t - 1),
        abs(result["heat_slope_W"] / h - 1),
    ]


def wall(pilot):
    raw = {(e["order"], e["hz"]): e for e in read("../wall/loops.json")}
    data = read("results.json")
    assert {"8", "12", "16"} <= data.keys()
    for e in pilot:
        match = next(r for r in data["8"] if r["hz"] == e["hz"])
        section = "corrected" if e["corrected"] else "original"
        key = "clean" if e["corrected"] else "raw"
        assert abs(e["magnetic"] - match[key]) < 1e-9
        assert abs(z(e, "air") - z(match[section], "air")) < 1e-12

    print("MHz q   raw clean weak air err lossy err min/max work")
    print("      air/S, S error, T error, heat slope error (%) and loaded heat (uW)")
    for order in sorted(data, key=int):
        series = data[order]
        assert [e["hz"] for e in series] == FREQUENCIES
        for e in series:
            hz = e["hz"]
            assert int(order) == e["order"] and e["counts"] == [4, 1, 8]
            if baseline := raw.get((e["order"], hz)):
                assert abs(baseline["magnetic"] - e["raw"]) < 1e-10
                assert abs(z(baseline, "air") - z(e["original"], "air")) < 1e-12
            for key in ("air_work", "lossy_work"):
                assert e[key]["difference"] < 1e-12
            assert max(e["relative_air"], e["relative_lossy"]) < 1e-5
            assert z(e["corrected"], "material").imag < 0
            print(
                f"{hz / 1e6:g} {order}",
                *(
                    f"{e[k]:.4g}"
                    for k in ("raw", "clean", "weak", "relative_air", "relative_lossy")
                ),
                *(f"{e[k]['smallest'] / e[k]['largest']:.3g}" for k in ("air_work", "lossy_work")),
            )
            for which in ("original", "corrected"):
                result = e[which]
                print(
                    f"      {which}",
                    *(f"{p * 100:.5g}" for p in scores(hz, result)),
                    f"{result['heat_W'] * 1e6:.6g}",
                )
                assert result["residual"] < 1e-8
                assert result["heat_W"] > 0 and result["heat_slope_W"] > 0
        for a, b in zip(series, series[1:]):
            assert abs(a["clean"] / b["clean"] - 100) < 1
    print("relative movements in % for air, S, T, loaded reaction, heat slope, loaded heat")
    for a, b in zip(data["8"], data["16"], strict=True):
        for which in ("original", "corrected"):
            movement(a["hz"], "q8/q16 " + which, a[which], b[which])
    for order in sorted(data, key=int):
        for row in data[order]:
            movement(row["hz"], "corrected/original q" + order, row["corrected"], row["original"])

    print("independent uncorrected q12 control, air/S, S error, T error, heat slope error (%)")
    companion = read("../wall/measurements.json")
    for key, hz in zip(("base", "low", "lower"), FREQUENCIES, strict=True):
        row = companion[key]
        assert row["hz"] == hz and row["order"] == 12 and row["counts"] == [4, 1, 8]
        direct = next(e["original"] for e in data["12"] if e["hz"] == hz)
        for name in ("air", "material", "mixed"):
            assert abs(z(direct, name) - z(row, name)) < 1e-12
        assert abs(direct["heat_slope_W"] - row["heat_slope_W"]) < 1e-12
        if hz == FREQ:
            assert abs(direct["heat_W"] - row["heat_W"]) < 1e-12
        v = scores(hz, row)
        print(f"{hz / 1e6:g}", *(f"{p * 100:.5g}" for p in v))
    print("71 kHz q8 material slope and heat slope compared with exact references")
    low = data["8"][-1]
    s, _, h = reference(low["hz"])
    assert z(low["original"], "material").imag > 0 > s.imag
    assert scores(low["hz"], low["corrected"])[1] < 0.1
    print(f"exact {s.imag:.6g} {h:.6g}")
    for key in ("original", "corrected"):
        row = low[key]
        print(f"{key} {z(row, 'material').imag:.6g} {row['heat_slope_W']:.6g}")

    print(
        "MHz q   energy ratio, relative residual, predicted current change, predicted/true air changes"
    )
    rows = read("indicator.json")
    assert {(row["order"], row["hz"]) for row in rows} == {(8, FREQUENCIES[-1])} | {
        (12, hz) for hz in FREQUENCIES
    }
    for row in rows:
        hz = row["hz"]
        assert row["indicator"] > 0 and row["predicted_current"] > 0
        match = next(e for e in data[str(row["order"])] if e["hz"] == hz)
        original = z(match["original"], "air")
        actual = z(match["corrected"], "air") - original
        predicted = z(row, "predicted_reaction")
        print(
            f"{hz / 1e6:g} {row['order']} {row['indicator']:.5g}",
            f"{row['extra_residual']:.5g} {row['predicted_current']:.5g}",
            f"{(predicted / original).real:.6g} {(actual / original).real:.6g}",
        )


def movement(hz, label, u, v):
    differences = [abs(z(u, k) / z(v, k) - 1) for k in ("air", "material", "mixed", "loaded")]
    differences.extend(abs(u[k] / v[k] - 1) for k in ("heat_slope_W", "heat_W"))
    print(f"{hz / 1e6:g} {label}", *(f"{100 * r:.5g}" for r in differences))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument(
        "--small", action="store_true", help="check the pilot and small fixtures only"
    )
    args = parser.parse_args()
    saved = controls()
    if not args.small:
        wall(saved)
