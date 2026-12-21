"""Supplementary integrated Ampère-law check of the frozen guided modes."""

import argparse
from pathlib import Path

from .check import HERE, MODES, read, require


def integrate(targets):
    import numpy as np

    from .collocation import A, CENTERS, K, MATERIALS, Pair, Samples
    from .power import cells

    output = []
    for row in targets:
        case = row["case"]
        pair = Pair(int(row["count"]), row["factor"], MATERIALS[case])
        p = complex(row["p_re"], row["p_im"]) if case == "lossy" else row["p_re"]
        mode = pair.mode(p)
        angle = (np.arange(101) + 0.21) * (2 * np.pi / 101)
        metallic = []
        for i, center in enumerate(CENTERS):
            positions = center + A * np.exp(1j * angle)
            samples = Samples(pair.coats[i], positions, angle)
            field = samples.fields(p, pair.materials[i]).apply(mode.coefficients[i + 1])
            metallic.append(A * field.ht.mean())
        ratio = metallic[1] / metallic[0]
        require(abs(ratio - complex(row["ratio_re"], row["ratio_im"])) < 1e-8, "current mismatch")
        for order, lengths in ((16, 14), (24, 20), (32, 28)):
            displacement = np.zeros(3, complex)
            radius = lengths / (K * np.sqrt(p * p - 1)).real
            for i in range(2):
                for j, (x, theta, weight) in enumerate(cells(order, radius, i)):
                    index = i + 1 if j == 0 else 0
                    sources = pair.coats[i] if index else pair.air
                    eps = pair.materials[i] if index else 1
                    field = Samples(sources, x, theta).fields(p, eps)
                    ez = field.ez @ mode.coefficients[index]
                    displacement[index] += eps * (weight @ ez)

            # eta0 * I_disp = j k0 integral(e Ez), eta0 * I_core = -j 2pi a mean(ht) / k0.
            displacement *= -(K**2) / (2 * np.pi * metallic[0])
            values = dict(case=case, mode=row["mode"], order=order, lengths=lengths)
            for name, current in zip(
                ("core2", "air", "jacket1", "jacket2"), (ratio, *displacement)
            ):
                values[name + "_re"] = current.real
                values[name + "_im"] = current.imag
            output.append(values)
    return output


def replay(path):
    rates = {order: {} for order in (16, 24, 32)}
    for row in read(path):
        key = row["case"], row["mode"]
        values = rates[row["order"]]
        require(key not in values, "duplicate mode")
        core, *displacement = (
            complex(row[name + "_re"], row[name + "_im"])
            for name in ("core2", "air", "jacket1", "jacket2")
        )
        values[key] = abs(1 + core + sum(displacement)) / (1 + abs(core))
    for order, values in rates.items():
        require(values.keys() == MODES, "expected five modes")
        error = max(values.values())
        print(f"Order {order} maximum axial current imbalance  {error:.3g}")
        if order == 32:
            require(error < 1e-7, "excess current imbalance")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, help="Recompute and write this CSV before checking")
    args = parser.parse_args()
    if args.output:
        from .study import write

        write(args.output, integrate(read(HERE / "results.csv")))
    replay(args.output or HERE / "ampere.csv")
