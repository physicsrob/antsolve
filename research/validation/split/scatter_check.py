"""Audit the split cube's powers and vector fields with the standard library."""

from itertools import product
from math import isclose, isfinite, pi, sqrt

from .check import HERE, read, require

VOLUME = (8, 12, 16, 24, 32, 48)
SURFACE = (2, 4, 6, 8)
PAIRS = ((2, 8), (4, 12), (6, 16), (8, 24), (8, 32), (8, 48))
POWERS = ("extinction_W", "scattered_W", "heat_W")
AXES = ((1, 0, 0), (0, 1, 0), (0, 0, 1))
VIEWS = AXES + tuple(tuple(-q for q in d) for d in AXES) + tuple(product((-1, 1), repeat=3))


def check_row(row):
    require(0 <= row["residual"] < 1e-9, "linear solve residual")
    require(all(isfinite(row[k]) and row[k] > 0 for k in POWERS), "nonphysical power")
    total = row["extinction_W"]
    heat = row["heat_W"]
    scattering = row["scattered_W"]
    require(isclose(scattering, row["scattered8_W"], rel_tol=1e-8), "angular integration")
    require(isclose(total, heat + scattering, rel_tol=1e-8), "power balance")
    fields = []
    for i, direction in enumerate(VIEWS):
        f = tuple(complex(row[f"f{i}_{c}_re"], row[f"f{i}_{c}_im"]) for c in "xyz")
        require(all(isfinite(abs(x)) for x in f), "nonfinite field")
        require(abs(sum(x * y for x, y in zip(f, direction))) < 1e-12, "longitudinal field")
        fields.extend(f)
    # The third direction is forward (+z). Recompute from the stored phasor.
    k = 6.283185308 * 1e9 / 299.8e6
    forward = -2 * pi * row[f"f2_{row['polarization']}_im"] / (k * 376.73)
    require(isclose(forward, row["optical_W"], rel_tol=1e-11), "forward field")
    require(isclose(total, forward, rel_tol=1e-8), "optical theorem")
    return tuple(fields)


def samples(rows):
    expected = [
        (method, n, pol)
        for method, grid in (("volume", VOLUME), ("surface", SURFACE))
        for n in grid
        for pol in "xy"
    ]
    keys = [(r["method"], r["side_cells"], r["polarization"]) for r in rows]
    require(keys == expected, "missing, misplaced or duplicate scatter case")
    return {k: {**row, "fields": check_row(row)} for k, row in zip(keys, rows, strict=True)}


def relative(a, reference):
    """Relative errors in the three powers and the entire 42-component phasor."""
    pairs = list(zip(a["fields"], reference["fields"], strict=True))
    scale = sum(abs(y) ** 2 for _, y in pairs)
    field_error = sqrt(sum(abs(x - y) ** 2 for x, y in pairs) / scale)
    return tuple(abs(a[k] / reference[k] - 1) for k in POWERS) + (field_error,)


def compare(db, pol):
    def surface(n):
        return db["surface", n, pol]

    def volume(n):
        return db["volume", n, pol]

    print(pol, "relative differences in extinction, scattering, heat, vector field")
    errors = []
    for s, v in PAIRS:
        delta = relative(surface(s), volume(v))
        print(f"surface {s}, volume {v:2}", *(f"{x:.4%}" for x in delta))
        errors.append(delta)
    changes = []
    for method, grid in ((surface, SURFACE), (volume, VOLUME)):
        change = relative(method(grid[-2]), method(grid[-1]))
        changes.append(change)
        print("last", method.__name__, "change", *(f"{x:.4%}" for x in change))
    require(all(x < y for x, y in zip(errors[-1], errors[0])), "refinement failure")
    require(max(errors[-1]) <= 0.02, "unresolved final discrepancy above 2%")
    require(
        all(x <= 2 * (a + b) for x, a, b in zip(errors[-1], *changes, strict=True)),
        "final difference exceeds twice the sum of the two refinement steps",
    )


def flux(r):
    require(0 <= r["residual"] < 1e-9, "lossless residual")
    total = r["extinction_W"]
    require(isfinite(total) and total > 0, "incident work")
    for medium in ("vacuum", "low", "high"):
        power = r[medium + "14_W"]
        require(isfinite(power) and power >= 0, "nonphysical outward flux")
        require(isclose(power, r[medium + "10_W"], rel_tol=1e-7), "flux quadrature")
    spurious = r["low14_W"] + r["high14_W"]
    defect = abs(total - r["vacuum14_W"] - spurious) / total
    return spurious, defect


def lossless(rows, gauss):
    expected = [(n, pol) for n in SURFACE for pol in "xy"]
    require(
        [(r["side_cells"], r["polarization"]) for r in rows] == expected,
        "lossless cases",
    )
    require(
        [(r["side_cells"], r["polarization"]) for r in gauss] == expected[:2],
        "smooth quadrature controls",
    )
    previous = {"x": float("inf"), "y": float("inf")}
    for r in rows:
        spurious, defect = flux(r)
        pol = r["polarization"]
        if r["side_cells"] == 2:
            # Both original two-cell rows miss 1e-8. Verify this separately
            # from the tighter rule run, retaining the original outward flux.
            fine, check = flux(gauss["xy".index(pol)])
            require(1e-8 < defect < 2e-7 and check < 1e-11, "unexplained coarse defect")
            require(isclose(spurious, fine, rel_tol=1e-5), "coarse flux depends on quadrature")
            print(pol, f"coarse identity missed 1e-8 ({defect:.2g}), finer rule {check:.2g}")
        else:
            require(defect < 1e-8, "lossless identity")
        require(spurious < previous[pol], "auxiliary radiation did not decrease")
        previous[pol] = spurious
        print(
            int(r["side_cells"]),
            pol,
            f"auxiliary flux {spurious * 1e9:.4f} nW",
            f"({spurious / r['extinction_W']:.4%} of extinction)",
        )


def main():
    db = samples(read(HERE / "scatter.csv", {"method", "polarization"}))
    for pol in "xy":
        compare(db, pol)
    lossless(
        read(HERE / "leakage.csv", {"polarization"}),
        read(HERE / "leakage-gauss.csv", {"polarization"}),
    )


if __name__ == "__main__":
    main()
