"""Compare like-for-like shifts, fields and heat on the saved panel meshes."""

from argparse import ArgumentParser
from pathlib import Path

from .check import (
    HERE,
    REFERENCE,
    archive,
    balance,
    check_power,
    check_regions,
    far,
    fraction,
    read,
    reference,
    require,
    stationary,
    z,
)

# Panel count, panels across the span, integration order.
MESHES = {
    "standard": (51, 3, 10),
    "coarse": (52, 4, 10),
    "fine": (104, 8, 10),
    "order": (104, 8, 14),
    "edge": (184, 24, 10),
}


def compare(name, folder, targets):
    ref = reference(name, targets)
    slope = check_regions(name, targets)
    meshes = MESHES | {"close": (296, 40, 12)} if name == "wide" else MESHES
    rows = read(folder / f"routed_{name}.csv", meshes)
    bare = stationary(ref["bare"])
    for grid, data in rows.items():
        for case, row in data.items():
            label = f"{name}/{grid}/{case}"
            require((row["panels"], row["parts"], row["order"]) == meshes[grid], label)
            check_power(row, case, label)
            require(0 <= row["residual"] < 1e-7, f"{label} residual")
            require(abs(balance(row)) < 1e-5, f"{label} imbalance")
        metal = z(data["bare"])
        if name == "wide":
            gap = (z(data["lossless"]) - metal) - (archive("lossless") - archive("bare"))
            print(f"  {grid} lossless shift vs integral equation {gap:.6f} Ω")
        require(abs(z(data["transparent"]) - metal) < 1e-7, f"{name}/{grid} transparent")
        print(f"  {grid}, bare error {abs(metal - bare):.6f} Ω")
        for case in ("lossless", "lossy"):
            exact = stationary(ref[case])
            row = data[case]
            shift = z(row) - metal
            error = shift - (exact - bare)
            print(
                f"    {case}: Z error {abs(z(row) - exact):.6f} Ω, "
                f"shift {shift:.6f} Ω, error {error:.6f} Ω "
                f"({100 * abs(error / (exact - bare)):.5f}%), "
                f"broadside error {100 * abs(far(row) / far(ref[case]) - 1):.5f}%"
            )
            if case == "lossy":
                derivative = complex(row["slope_re"], row["slope_im"])
                bound = 2 * abs(z(row)) ** 2 * row["heat_W"] / 0.01
                require(0 < abs(derivative) <= (1 + 1e-8) * bound, f"{grid} loss sensitivity")
                print(
                    f"    derivative {derivative:.6f} Ω, error {100 * abs(derivative / slope - 1):.5f}%"
                )
                print(
                    f"    heat {row['heat_W'] * 1e6:.6f} µW "
                    f"({100 * (row['heat_W'] / ref[case]['heat_W'] - 1):+.5f}%), "
                    f"per accepted watt {1000 * fraction(row):.6f} mW "
                    f"({100 * (fraction(row) / fraction(ref[case]) - 1):+.5f}%)"
                )
    # Check the reported agreement on 184 panels, without assuming
    # further panel refinement will remove the coating-model error.
    last = rows["edge"]
    for state in ("lossless", "lossy"):
        change = z(last[state]) - z(last["bare"])
        target = stationary(ref[state]) - bare
        require(abs(change / target - 1) < 0.002, f"{name} {state} shift")
        require(abs(far(last[state]) / far(ref[state]) - 1) < 0.001, f"{name} {state} field")
    row, target = last["lossy"], ref["lossy"]
    require(abs(row["heat_W"] / target["heat_W"] - 1) < 0.01, f"{name} heat")
    require(abs(fraction(row) / fraction(target) - 1) < 0.01, f"{name} fraction")
    derivative = complex(row["slope_re"], row["slope_im"])
    require(abs(derivative / slope - 1) < 0.01, f"{name} derivative")
    # A separate regression check on the projected model. Keep the
    # original acceptance criteria above, including the broadside test.
    observables = {
        "lossy shift": (z(row) - z(last["bare"])) / (stationary(target) - bare),
        "field": far(row) / far(target),
        "heat": row["heat_W"] / target["heat_W"],
        "fraction": fraction(row) / fraction(target),
        "derivative": derivative / slope,
    }
    for key, ratio in observables.items():
        require(abs(ratio - 1) < 1e-4, f"{name} projected {key} regression")
    for case in ("bare", "lossless", "lossy"):
        fine = z(rows["fine"][case])
        order = abs(z(rows["order"][case]) - fine)
        edge = abs(z(rows["edge"][case]) - fine)
        print(f"  {case} quadrature change {order:.6g} Ω, refining panels {edge:.6g} Ω")
        require(order < 0.001, f"{name}/{case} quadrature change")
    require(abs(z(rows["edge"]["bare"]) - bare) < 0.002, f"{name} bare reference")
    if name == "wide":
        for case in ("lossless", "lossy"):
            expected = stationary(ref[case]).imag
            x = z(last[case]).imag
            require(abs(x - expected) < 0.003 and x * expected > 0, f"{case} near resonance")
            print(f"  {case} X {x * 1000:.5f} mΩ, Maxwell {expected * 1000:.5f} mΩ")
        close = z(rows["close"]["lossy"])
        drift = abs(close - z(last["lossy"]))
        print(f"  Reactance {close.imag * 1000:.5f} mΩ, 184 to 296 panels {drift * 1000:.5f} mΩ")
        require(drift < 1e-3, "near-zero refinement")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE)
    parser.add_argument("--targets", type=Path, default=HERE)
    args = parser.parse_args()
    for name in REFERENCE:
        compare(name, args.folder, args.targets)
