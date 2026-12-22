"""Cancel independent complex gain errors at the matched Cambridge ports."""

from itertools import combinations

import numpy as np

from ..transitions.board import replace
from ..transitions.compare import GRID, HERE, blocks, receive


def products(h):
    # Columns span all choices of two drive and two receive terminals.
    pairs = list(combinations(range(h.shape[-1]), 2))
    r, c = np.array([(r, c) for r in pairs for c in pairs]).transpose(1, 2, 0)
    u = h[..., r[0], c[0]] * h[..., r[1], c[1]]
    v = h[..., r[0], c[1]] * h[..., r[1], c[0]]
    length = np.hypot(abs(u), abs(v))
    if not np.all(np.isfinite(length) & (length > 0)):
        raise ValueError("indeterminate pair of through-wave products")
    return u / length, v / length


def distance(h, other):
    u, v = products(h)
    a, b = products(other)
    return abs(u * b - v * a)


def gains(two):
    (u, v), (w, x) = two.transpose(1, 2, 0)
    if (abs(two) == 0).any():
        raise ValueError("zero entry in the two-wire calibration")
    r = np.sqrt((u / x) * (v / w))
    s = (u / x) / r
    factor = np.array([[r * s, r], [s, np.ones_like(r)]]).transpose(2, 0, 1)
    check = two / factor
    np.testing.assert_allclose(check, check[:, ::-1, ::-1], rtol=1e-12, atol=1e-14)
    return factor


def ratio(h):
    c, d, _ = receive(h)
    if (abs(d) == 0).any():
        raise ValueError("zero differential transmission")
    return c / d


def report():
    def read(name):
        return np.loadtxt(HERE / f"{name}.csv", delimiter=",", skiprows=1)

    hz = 50e6 + GRID * (15e9 - 50e6) / 1600
    nominal, measured = read("nominal"), read("measurements")
    bare = {n: blocks(nominal, n, GRID) for n in (2, 3)}
    readings = {n: blocks(measured, n, GRID, measured=True) for n in (2, 3)}

    def cells(x):
        return " ".join(f"{v:.6f}" for v in x)

    def result(first, second):
        two = distance(first[2], second[2])
        three = distance(first[3], second[3])
        return np.array([two.mean(), three[:, 0].mean(), three.mean()])

    forward, reverse = ({n: v[j] for n, v in readings.items()} for j in (0, 1))
    print("Independent of gains, distances: two wires, pair in three, all in three")
    print("forward vs reciprocal", cells(result(forward, reverse)))

    # The lowest frequency is unusually sensitive to which cable was connected.
    def above_first(values):
        return {k: v[1:] for k, v in values.items()}

    print("excluding 50 MHz", cells(result(above_first(forward), above_first(reverse))))
    for name, target in (("forward", forward), ("reciprocal", reverse)):
        factor = gains(target[2])
        inner = factor[:, (0, 1), (1, 0)]
        print(
            name,
            "max |gain dB| and |phase deg|",
            cells([np.abs(20 * np.log10(abs(inner))).max(), abs(np.angle(inner, deg=True)).max()]),
        )

        def error(v):
            return abs(v - ratio(target[3])).mean()

        print(
            "c/d error for zero and measured two-wire", cells([error(0), error(ratio(target[2]))])
        )
        for portion in (0, 0.5, 1):
            model = {
                n: (replace(s, hz, portion) if portion else s)[:, n:, :n] for n, s in bare.items()
            }
            raw = model[3][:, :2, :2]
            corrected = raw * factor
            print(
                "taper",
                portion,
                "distances",
                cells(result(model, target)),
                "excluding 50 MHz",
                cells(result(above_first(model), above_first(target))),
                "c/d error before and after",
                cells([error(ratio(raw)), error(ratio(corrected))]),
            )


if __name__ == "__main__":
    report()
