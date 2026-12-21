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
        print(name, row["n"], "volume quadrature", row["quadrature"])
        for mode in ("raw", "fixed"):
            r = row[mode]
            slope = relative(z(r, "dY"), z(row, "dY"))
            heat = relative(r["dP"], row["dP"])
            air = abs((z(r, "Y") - z(row, "bare")) / z(row, "dY"))
            print(f"  {mode} slope={100 * slope:.6g} heat={100 * heat:.6g} air/S={100 * air:.5g}")
        a, b = row["raw"], row["fixed"]
        print(
            "  movement in dY, dP (%)",
            100 * relative(z(b, "dY"), z(a, "dY")),
            100 * relative(b["dP"], a["dP"]),
        )


def finite(data):
    print("Finite contrast controls")
    for name in ("two8", "two12", "strong", "earth"):
        row = data[name]
        for mode in ("raw", "fixed"):
            r = row[mode]
            balance = (r["radiated"] + r["earth"] + sum(r["heat"])) / r["input"] - 1
            print(
                f"{name} {mode} Z={z(r, 'Z'):.8g} heat={r['heat']} balance={balance:.4g} reciprocity={r['reciprocity']:.4g} residual={r['residual']:.3g}"
            )
            if "slope" in r:
                print(
                    "  heat slope",
                    r["slope"],
                    "finite difference",
                    r["centered"],
                    "relative",
                    relative(r["slope"], r["centered"]),
                )
        difference(row["fixed"], row["raw"])
    for mode in ("raw", "fixed"):
        print("order sensitivity", mode)
        difference(data["two8"][mode], data["two12"][mode])


def difference(a, b):
    changes = [relative(x, y) for x, y in zip(a["heat"], b["heat"], strict=True)]
    print(
        "  relative change (%) in impedance and both heats",
        100 * relative(z(a, "Z"), z(b, "Z")),
        *(100 * v for v in changes),
    )


def legacy():
    print("Existing air check margins, fraction of original tolerance")
    for row in read("legacy.json"):

        def fraction(mode):
            val = z(row, mode)
            return abs(z(row, "expected") - val) / (2e-7 + 1e-8 * abs(val))

        print(
            "plate" if row["plate"] else "bare", row["key"], fraction("raw"), fraction("corrected")
        )
        assert fraction("raw") < 1


if __name__ == "__main__":
    data = read("systems.json")
    weak(data)
    finite(data)
    legacy()
