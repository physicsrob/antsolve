"""Report changes in observables, stored references and numerical checks. Standard library only."""

import json
from math import isfinite
from pathlib import Path

HERE = Path(__file__).parent


def read(name):
    def finite(x):
        if isinstance(x, dict):
            return all(finite(e) for e in x.values())
        if isinstance(x, list):
            return all(finite(e) for e in x)
        return isinstance(x, str) or isfinite(x)

    data = json.loads((HERE / name).read_text())
    assert finite(data)
    return data


def z(row, key):
    return complex(*row[key])


def relative(a, b):
    return abs(a / b - 1)


def weak(data):
    print("Transparent volume relative errors (%) and residual scales")
    for name in ("low8", "low12", "hf", "vhf", "soil"):
        row = data[name]
        assert row["n"] == 129 and row["quadrature"] < 0.002
        print(name, row["n"], "volume quadrature", row["quadrature"])
        for mode in ("raw", "fixed"):
            r = row[mode]
            slope = relative(z(r, "dY"), z(row, "dY"))
            heat = relative(r["dP"], row["dP"])
            air = abs((z(r, "Y") - z(row, "bare")) / z(row, "dY"))
            assert r["residual"] < 1e-8
            if mode == "fixed":
                assert max(slope, heat) < 0.03
            print(f"  {mode} slope={100 * slope:.6g} heat={100 * heat:.6g} air/S={100 * air:.5g}")
        a, b = row["raw"], row["fixed"]
        print(
            "  movement in dY, dP (%)",
            100 * relative(z(b, "dY"), z(a, "dY")),
            100 * relative(b["dP"], a["dP"]),
        )
    for mode in ("raw", "fixed"):
        a, b = data["low8"][mode], data["low12"][mode]
        material = relative(z(a, "dY"), z(b, "dY"))
        heat = relative(a["dP"], b["dP"])
        print(mode, "order movement (%) in dY, dP", material * 100, heat * 100)
        if mode == "fixed":
            assert max(material, heat) < 1e-4


def finite(data):
    print("Finite contrast controls")
    for name in ("two8", "two12", "strong", "earth"):
        row = data[name]
        assert row["n"] == 273
        for mode in ("raw", "fixed"):
            r = row[mode]
            balance = (r["radiated"] + r["earth"] + sum(r["heat"])) / r["input"] - 1
            assert len(r["heat"]) == 2 and min(r["heat"]) > 0 and r["input"] > 0
            assert abs(balance) < 1e-8 and r["reciprocity"] < 1e-7
            assert r["residual"] < 1e-8
            print(
                f"{name} {mode} Z={z(r, 'Z'):.8g} heat={r['heat']} balance={balance:.4g}"
                f" reciprocity={r['reciprocity']:.4g} residual={r['residual']:.3g}"
            )
            if name == "earth":
                assert relative(r["slope"], r["centered"]) < 1e-6
                print(
                    "  heat slope",
                    r["slope"],
                    "finite difference",
                    r["centered"],
                    "relative",
                    relative(r["slope"], r["centered"]),
                )
        impedance, _, *heats = difference(row["fixed"], row["raw"])
        if name in ("strong", "earth"):
            assert impedance < 1e-6 and max(heats) < 2e-5
    for mode in ("raw", "fixed"):
        print("order sensitivity", mode)
        changes = difference(data["two8"][mode], data["two12"][mode])
        if mode == "fixed":
            assert max(changes) < 2e-4
    print(
        "ground heat derivative change",
        relative(data["earth"]["fixed"]["slope"], data["earth"]["raw"]["slope"]),
    )


def difference(a, b):
    changes = [
        relative(z(a, "Z"), z(b, "Z")),
        relative(z(a, "Z").real, z(b, "Z").real),
        *(relative(x, y) for x, y in zip(a["heat"], b["heat"], strict=True)),
    ]
    print(
        "  relative change (%) in complex impedance, resistance and both heats",
        *(100 * v for v in changes),
    )
    return changes


def legacy():
    print("Existing air check margins, fraction of original tolerance")
    rows = read("legacy.json")
    assert {(r["plate"], r["key"]) for r in rows} == {
        (p, k) for p in (False, True) for k in ("Z", "S", "Zx")
    }
    for row in rows:

        def fraction(mode):
            val = z(row, mode)
            return abs(z(row, "expected") - val) / (2e-7 + 1e-8 * abs(val))

        print(
            "plate" if row["plate"] else "bare", row["key"], fraction("raw"), fraction("corrected")
        )
        assert fraction("raw") < 1
        assert (fraction("corrected") > 1) == (row["key"] == "Zx")
        if row["key"] == "Zx":
            print("  absolute change", abs(z(row, "raw") - z(row, "corrected")))


if __name__ == "__main__":
    data = read("systems.json")
    weak(data)
    finite(data)
    legacy()
