"""Compare saved numerical results to the graph, with no solver dependencies."""

from argparse import ArgumentParser
import csv
from io import StringIO
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
LOADED = HERE.parent / "ilic" / "loaded.csv"
DOT_OHM = 9
DOT_MHZ = 0.6


def read(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def impedance(row, family):
    return complex(float(row[family + "_r"]), float(row[family + "_x"]))


def compare(anchors, solutions):
    for n, (r, x) in sorted(anchors.items()):
        values = sorted(
            (s for s in solutions if int(s["n"]) == n and s["drive"] == "p6"),
            key=lambda s: int(s["level"]),
        )
        prev, best = values[-2:]
        if int(prev["level"]) >= int(best["level"]):
            raise ValueError("need two distinct refinements at each anchor")
        if any(abs(float(a["mhz"]) - float(best["mhz"])) > 1e-5 for a in (r, x)):
            raise ValueError("frequency grid changed")
        reference = complex(float(r["loaded_ohm"]), float(x["loaded_ohm"]))
        bare = impedance(best, "bare")
        z = impedance(best, "loaded")
        dy = 1e6 * (1 / z - 1 / bare)
        if abs(dy - complex(float(best["delta_g_us"]), float(best["delta_b_us"]))) > 1e-4:
            raise ValueError("admittance change does not reproduce")

        def within(part, value):
            if not part["bare_min_ohm"]:
                return ""
            return int(float(part["bare_min_ohm"]) <= value <= float(part["bare_max_ohm"]))

        yield dict(
            n=n,
            mhz=r["mhz"],
            previous_level=prev["level"],
            level=best["level"],
            bare_r_in_trace=within(r, bare.real),
            bare_x_in_trace=within(x, bare.imag),
            r_ohm=round(z.real, 3),
            x_ohm=round(z.imag, 3),
            r_minus_plot_ohm=round(z.real - reference.real, 3),
            x_minus_plot_ohm=round(z.imag - reference.imag, 3),
            complex_miss_ohm=round(abs(z - reference), 3),
            complex_miss_pct=round(100 * abs(z / reference - 1), 3),
            last_mesh_step_ohm=round(abs(z - impedance(prev, "loaded")), 3),
            delta_g_us=round(dy.real, 3),
            delta_b_us=round(dy.imag, 3),
        )


def admittance_bounds(intervals):
    # On these rectangles R > |X| and each X has a fixed sign, so both
    # components of 1/(R+jX) attain extrema at the corners.
    (rlo, rhi), (xlo, xhi) = intervals
    if not rhi > rlo > max(abs(xlo), abs(xhi)) or xlo * xhi <= 0:
        raise ValueError("the corner rule requires R > |X| with X of fixed sign")
    values = [1e6 / complex(*pair) for pair in product(*intervals)]
    return [
        (min(component), max(component))
        for component in ([v.real for v in values], [v.imag for v in values])
    ]


def peak_ranges(anchors, frequency_error):
    """Estimate how admitting a horizontal reading error changes the comparison."""
    bare, full = [], []
    for part, marker in enumerate(anchors[26]):
        bare.append((float(marker["bare_min_ohm"]), float(marker["bare_max_ohm"])))
        z = float(marker["loaded_ohm"])
        secant = max(abs(z - float(anchors[i][part]["loaded_ohm"])) for i in (25, 27))
        width = DOT_OHM + frequency_error * secant * 60 / 590
        full.append((z - width, z + width))
    return [
        (lo - b, hi - a)
        for (lo, hi), (a, b) in zip(admittance_bounds(full), admittance_bounds(bare), strict=True)
    ]


def assessment(path=LOADED):
    points = read(HERE / "plot.csv")
    anchors = {
        n: tuple(
            next(p for p in points if int(p["n"]) == n and p["part"] == part) for part in ("R", "X")
        )
        for n in (14, 19, 25, 26, 27, 40)
    }
    rows = list(compare(anchors, read(path)))
    out = StringIO()
    wr = csv.DictWriter(out, rows[0].keys(), lineterminator="\n")
    wr.writeheader()
    wr.writerows(rows)
    return out.getvalue(), {f: peak_ranges(anchors, f) for f in (0, DOT_MHZ)}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--loaded", type=Path, default=LOADED)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report, ranges = assessment(args.loaded)
    print(report, end="")
    for width, ((g0, g1), (b0, b1)) in ranges.items():
        print(f"265.67 MHz ± {width:g} MHz, ΔG {g0:.2f} to {g1:.2f} µS, ΔB {b0:.2f} to {b1:.2f} µS")
    path = HERE / "comparison.csv"
    if args.write:
        path.write_text(report)
    elif path.read_text() != report:
        raise AssertionError("the comparison changed")
