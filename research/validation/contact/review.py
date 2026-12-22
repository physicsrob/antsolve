"""Check the archived run and render the two independent observables with standard Python."""

import argparse
import csv
import math
from pathlib import Path

INK = "#142e42"
TEAL = "#007b76"
SLATE = "#50687b"


def table(folder, name):
    with (folder / f"{name}.csv").open() as file:
        rows = list(csv.DictReader(file))
    for row in rows:
        for key, value in row.items():
            if key != "case" and value:
                row[key] = float(value)
                if not math.isfinite(row[key]):
                    raise ValueError(f"nonfinite {key} in {name}.csv")
    return rows


def z(row, prefix=""):
    return complex(row[prefix + "R_ohm"], row[prefix + "X_ohm"])


def check(folder):
    measured, controls, numerical, power, current = [
        table(folder, name) for name in ("predictions", "controls", "numerical", "power", "current")
    ]
    if [len(rows) for rows in (measured, controls, numerical, power, current)] != [
        14,
        28,
        15,
        4,
        12,
    ]:
        raise ValueError("incomplete experiment")
    solved = measured + controls + numerical
    for row in solved:
        if (
            row["residual"] > 2e-8
            or row["min_charge_m"] <= 0
            or row["accepted_mW"] < row["sky_mW"] + row["propagating_soil_mW"]
        ):
            raise ValueError(f"failed numerical diagnostics for {row}")
    print(f"Maximum equation residual {max(r['residual'] for r in solved):.4g}")

    def least_work(rows):
        return min(r["min_work_ohm"] / r["max_work_ohm"] for r in rows)

    tangent = [r for r in solved if not r["clearance_mm"]]
    print(f"Worst relative work eigenvalue {least_work(solved):.4g}")
    print(f"Worst at tangency {least_work(tangent):.4g}")
    if least_work(tangent) < -1e-8:
        raise ValueError("inspect negative loss in tangent assembly")

    for case in ("count", "height", "length"):
        group = [row for row in measured if row["case"] == case]
        error = [abs(z(row) - z(row, "read_")) for row in group]
        print(f"{case} mean absolute impedance error {sum(error) / len(error):.4f} ohm")

    def geometry(r):
        return r["count"], r["height_mm"], r["vertical_ft"], r["radial_ft"]

    references = {geometry(row): row for row in measured}
    if len(references) != len(measured):
        raise ValueError("duplicate measured case")
    isolated = [r for r in controls if r["case"] == "isolated"]
    differences = [abs(z(r) - z(references[geometry(r)])) for r in isolated]
    print(f"Largest change for isolated jacket above ground {max(differences):.4g} ohm")
    print(f"Worst relative work eigenvalue for that control {least_work(isolated):.4g}")
    trim = {
        (r["clearance_mm"], r["radial_ft"]): r["R_ohm"]
        for r in measured + controls
        if r["case"] in ("length", "trim_clearance")
    }
    for gap in (0, 0.5, 2, 10):
        print(f"At {gap:g} mm, R(27 ft) minus R(33 ft) {trim[gap, 27] - trim[gap, 33]:+.4g} ohm")
    for row in numerical:
        ref = references[geometry(row)]
        print(
            f"{row['case']} {row['panels']:g} panels, M={row['angular']:g}, "
            f"impedance change {abs(z(row) - z(ref)):.6g} ohm"
        )
    counts = sorted((r for r in measured if r["case"] == "count"), key=lambda r: r["count"])
    if [int(r["count"]) for r in counts] != [4, 8, 16, 32, 64]:
        raise ValueError("incomplete count comparison")
    for row in power:
        for src, ref in (
            ("accepted", "accepted"),
            ("sky", "sky"),
            ("propagating", "propagating_soil"),
        ):
            if not math.isclose(row[src + "_W"] * 1000, counts[0][ref + "_mW"], rel_tol=1e-9):
                raise ValueError("mismatch between power and impedance runs")
        balance = (
            sum(row[k + "_W"] for k in ("sky", "propagating", "static", "remainder"))
            / row["accepted_W"]
            - 1
        )
        if abs(balance - row["balance"]) > 1e-9:
            raise ValueError("inconsistent power ledger")
    print(f"Refined power balance {power[-1]['balance']:.6g}")
    if abs(power[-1]["balance"]) > 1e-4:
        raise ValueError("inspect power discrepancy")
    for field in ("read", "nominal", "lift_0p5_mm", "lift_2_mm", "lift_10_mm"):
        peak = max(current, key=lambda row: row[field])
        print(f"{field} peak sample {peak['sample_ft']:g} ft at {peak[field]:.4f}")
    print(
        f"Maximum current refinement {max(abs(r['refined'] - r['nominal']) for r in current):.6g}"
    )
    print(
        f"RMS current error {math.sqrt(sum((r['nominal'] - r['read']) ** 2 for r in current) / len(current)):.6g}"
    )
    return counts, sorted(current, key=lambda r: r["sample_ft"])


def plot(counts, current):
    svg = [
        '<svg xmlns="http://www.w3.org/2000/svg" width="1030" height="425" viewBox="0 0 1030 425">',
        "<title>Feed resistance and radial current at 7.2 MHz</title>",
        "<desc>Measured values and the ideal tangent model. The resistance sweep and the current profile come from different runs.</desc>",
        '<rect width="1030" height="425" fill="white"/>',
        '<g font-family="DejaVu Sans, sans-serif">',
    ]

    def text(x, y, label, size=15, color=INK, anchor="start", weight=400):
        svg.append(
            f'<text x="{x:.2f}" y="{y:.2f}" font-size="{size}" font-weight="{weight}" '
            f'fill="{color}" text-anchor="{anchor}">{label}</text>'
        )

    def line(x, y, x2, y2, color, width=1):
        svg.append(
            f'<path d="M{x:.2f},{y:.2f} L{x2:.2f},{y2:.2f}" stroke="{color}" stroke-width="{width}"/>'
        )

    def dot(x, y):
        svg.append(
            f'<circle cx="{x:.2f}" cy="{y:.2f}" r="4.8" fill="{INK}" stroke="white" stroke-width="1.2"/>'
        )

    text(40, 40, "Insulated radials at 7.2 MHz", 24, weight=700)
    dot(613, 33)
    text(628, 39, "Severns")
    line(730, 33, 764, 33, TEAL, 3)
    text(776, 39, "Jacket touching soil")

    def panel(x0, title, xlabel, ticks, scaled, data, pred, read, top, step):
        text(x0, 86, title, 18, weight=700)
        for j in range(round(top / step) + 1):
            y = 336 - 224 * j * step / top
            line(x0, y, x0 + 410, y, "#d5dfe6")
            text(x0 - 12, y + 5, f"{j * step:g}", color=SLATE, anchor="end")
        for v in ticks:
            text(x0 + 410 * scaled(v), 360, str(v), color=SLATE, anchor="middle")
        text(x0 + 205, 396, xlabel, 16, anchor="middle")
        values = []
        for row in data:
            x = x0 + 410 * scaled(row["count"] if "count" in row else row["sample_ft"])
            values.append((x, 336 - 224 * row[pred] / top, 336 - 224 * row[read] / top))
        path = " ".join(f"{x:.2f},{y:.2f}" for x, y, _ in values)
        svg.append(f'<polyline points="{path}" stroke="{TEAL}" stroke-width="3" fill="none"/>')
        for x, y, yo in values:
            svg.append(f'<circle cx="{x:.2f}" cy="{y:.2f}" r="3" fill="{TEAL}"/>')
            dot(x, yo)

    panel(
        70,
        "Feed resistance (Ω)",
        "Number of radials",
        [4, 8, 16, 32, 64],
        lambda x: math.log2(x / 4) / 4,
        counts,
        "R_ohm",
        "read_R_ohm",
        150,
        30,
    )
    top = max(1.5, math.ceil(2 * max(r["nominal"] for r in current)) / 2)
    panel(
        575,
        "Current relative to the 1 ft sample",
        "Distance along one of four radials (ft)",
        [0, 6, 12, 18, 24, 30, 33],
        lambda x: x / 33,
        current,
        "nominal",
        "read",
        top,
        0.5,
    )
    svg.append("</g></svg>")
    return "\n".join(svg) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=Path(__file__).parent)
    parser.add_argument("--plot", action="store_true")
    args = parser.parse_args()
    data = check(args.folder)
    if args.plot:
        (args.folder / "comparison.svg").write_text(plot(*data), encoding="utf-8")


if __name__ == "__main__":
    main()
