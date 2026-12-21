"""Check recorded physics and numerical controls using only the standard library."""

import json
from math import isfinite
from pathlib import Path

from ...field.wall.control import reference

HERE = Path(__file__).parent


def read(name):
    def validate(x):
        if isinstance(x, dict):
            for value in x.values():
                validate(value)
        elif isinstance(x, list):
            for value in x:
                validate(value)
        else:
            assert isfinite(x)

    data = json.loads((HERE / name).read_text())
    validate(data)
    return data


def ratio(value, target):
    return abs(value / target - 1)


def pair(z):
    return complex(*z)


def slopes(data):
    print("case       raw, corrected material and heat errors (%), then changes (%)")
    for name in ("wall8", "wall12", "refined8", "refined12", "wall50", "wall160"):
        row = data[name]
        s, _, h = reference(row["hz"], 256)
        assert ratio(s, pair(row["exact"])) < 1e-12
        assert ratio(h, row["heat_reference"]) < 1e-12
        assert row["doubled_rule"] < 1e-8
        a, b = row["raw"], row["fixed"]
        assert max(a["residual"], b["residual"]) < 1e-8
        x, y = pair(a["material"]), pair(b["material"])
        raw, fixed = ratio(x, s), ratio(y, s)
        heat, corrected = ratio(a["heat"], h), ratio(b["heat"], h)
        shift = ratio(y, x), ratio(b["heat"], a["heat"])
        print(f"{name:9s}", *(f"{100 * r:.6g}" for r in (raw, fixed, heat, corrected, *shift)))
        if name.startswith("refined"):
            assert max(fixed, corrected) < 0.005
        elif row["hz"] > 1e6:
            assert max(shift) < 1e-4
        else:
            assert max(fixed, corrected) < 0.09
        if name == "wall8":
            assert x.imag > 0 > y.imag
            fd = [ratio(pair(r["slope"]), y) for r in row["centered"]]
            print("  centered slope errors", *(f"{v:.3g}" for v in fd))
            assert len(fd) == 2 and max(fd) < 1e-4
            print("  slope imaginary parts (nVA)", x.imag * 1e9, y.imag * 1e9, s.imag * 1e9)
    for mesh in ("wall", "refined"):
        a, b = data[mesh + "8"], data[mesh + "12"]
        for flag in ("raw", "fixed"):
            delta = ratio(pair(a[flag]["material"]), pair(b[flag]["material"]))
            dh = ratio(a[flag]["heat"], b[flag]["heat"])
            print(mesh, flag, "q8/q12 movements (%)", delta * 100, dh * 100)
            if flag == "fixed":
                assert max(delta, dh) < 1e-4


def sphere(data):
    def largest(a, b):
        return max(ratio(pair(x), pair(y)) for x, y in zip(a, b, strict=True))

    print("ka, worst corrected field and derivative errors (%), relative shifts")
    for name in ("small", "ka1", "ka2", "ka3"):
        row = data[name]
        assert row["difference_step"] < 1e-7 and row["difference_order"] < 1e-12
        old, new = row["raw"], row["fixed"]
        a = largest(new["field"], row["reference"])
        b = largest(new["material"], row["material"])
        c = largest(new["field"], old["field"])
        d = largest(new["material"], old["material"])
        print(f"{row['ka']}: {100 * a:.6g} {100 * b:.6g} {c:.3g} {d:.3g}")
        assert max(c, d) < 1e-9
        if row["ka"] <= 1:
            assert a < 0.005 and b < 0.01


def main():
    data = read("measurements.json")
    slopes(data)
    sphere(data)
    torus = data["torus"]
    raw, fixed = torus["raw"], torus["fixed"]
    assert raw["local"] > 0.01 and fixed["local"] < 1e-9
    assert ratio(pair(fixed["global_pair"]), pair(raw["global_pair"])) < 1e-12
    assert ratio(fixed["mixed"], raw["mixed"]) < 1e-10
    print("torus fixed", fixed)
    for key, row in data.items():
        if key != "torus":
            change = row.get("near", row.get("change"))
            assert max(change[k] for k in ("diagonal", "work", "reciprocity")) < 1e-10
    print("independent disjoint-pair quadrature")
    pairs = read("direct.json")
    assert [r["k"] for r in pairs] == [0.001, 0.2, 2.5]
    for row in pairs:
        assert row["norm"] > 0 and row["weak_order"] < 1e-10
        assert max(row["direct_curl"], row["corrected"]) < 1e-6
        print(row)


if __name__ == "__main__":
    main()
