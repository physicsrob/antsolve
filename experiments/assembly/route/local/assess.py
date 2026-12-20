"""Recompute the local PEC test and panel-phase diagnostic from the saved rings."""

from argparse import ArgumentParser
import csv
from math import hypot, isfinite, sqrt
from pathlib import Path

from .rule import GRIDS, PROBES, SIDES, SPAN, STARTS, nodes, phase

HERE = Path(__file__).resolve().parent
TRACES = HERE.parents[1] / "predictions"


def read(path):
    with path.open(newline="") as file:
        return list(csv.DictReader(file))


def _control(grid):
    table = {
        "fine": "fine-exterior",
        "wire_axial": "wire_axial-trace",
        "wire_finer": "wire_finer-trace",
    }[grid]
    rows = read(TRACES / f"site-pec-{table}.csv")
    return {float(r["z_m"]): r for r in rows if r["location"] == "plus"}


def records(path):
    values = {}
    for row in read(path):
        grid, side = row.pop("grid"), row.pop("leg")
        z, angles = float(row.pop("z_m")), int(row.pop("angles"))
        key = grid, side, z, angles
        r = {k: float(v) for k, v in row.items()}
        if key in values or not all(isfinite(v) for v in r.values()):
            raise ValueError(f"duplicate or invalid sample {key}")
        r["cos"] = complex(r.pop("cos_re_Vm"), r.pop("cos_im_Vm"))
        if min(r[k] for k in r if k != "cos") < 0 or abs(r["cos"]) > r["hoop_Vm"] * (1 + 1e-12):
            raise ValueError(f"invalid angular RMS {key}")
        values[key] = r
    return values


def summary(values, grid, side, start):
    level = GRIDS[grid]
    rules = [[], [], [], []]
    means = [0j] * level
    for z, w3, w7, w15 in nodes(start):
        _, d, _ = phase(level, z)
        row = values.pop((grid, side, z, 6))
        for rule, weight in zip(rules[:3], (w3, w7, w15), strict=True):
            if weight:
                rule.append((weight, d, row))
        if w3:
            rules[3].append((w3, d, values.pop((grid, side, z, 12))))
        # Each equal-length panel has total quadrature weight 1/level.
        panel = int((z - start) * level / SPAN)
        means[panel] += level * w15 * row["cos"]

    moment = (SPAN / level) ** 2 / 12
    for rule in rules:
        if abs(sum(w for w, _, _ in rule) - 1) > 1e-12:
            raise ValueError("weights do not cover the whole span")
        if abs(sum(w * d * d for w, d, _ in rule) - moment) > 1e-12:
            raise ValueError("check the second moment of the panel position")

    def rms(rule, key):
        return sqrt(sum(w * row[key] ** 2 for w, _, row in rule))

    best = rules[2]
    result = {}
    for component in ("hoop", "axial"):
        result[component] = [rms(rule, component + "_Vm") for rule in rules]
        result[component].append(rms(best, component + "_step_Vm"))
    result["both"] = [hypot(*v) for v in zip(result["hoop"], result["axial"], strict=True)]
    # Orthogonal projection on the signed offset inside each panel, times
    # the unit RMS harmonic sqrt(2) cos(phi). Fit both phasor components.
    slope = sum(w * d * row["cos"] for w, d, row in best) / moment
    share = abs(slope) ** 2 * moment / result["hoop"][2] ** 2
    if not 0 <= share <= 1 + 1e-12:
        raise ValueError("invalid fraction of mean square in the cosine projection")
    tested = sqrt(sum(abs(x) ** 2 for x in means) / level)
    return result, slope, share, tested


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("table", type=Path, nargs="?", default=HERE / "rings.csv")
    values = records(p.parse_args().table)
    print("All fields in mV/m. Fitted slope in V/m².")
    print("Level 3, positive leg, approaching the 13.88 m seam from below")
    for (grid, side, z, _), row in sorted(values.items()):
        if grid == "wire_finer" and side == "plus" and 13.875 <= z < 13.88:
            print(
                f"  {(13.88 - z) * 1e6:.6g} µm, hoop={1000 * row['hoop_Vm']:.6g},"
                f" axial={1000 * row['axial_Vm']:.6g}, axial step={1000 * row['axial_step_Vm']:.6g}"
            )
    print("Changes isolate axial sampling (7→15), angular sampling (6→12) and exterior approach.")
    previous = {}
    maxima = {}
    for grid, level in GRIDS.items():
        control = _control(grid)
        for start in STARTS:
            for side in SIDES:
                result, slope, share, tested = summary(values, grid, side, start)
                print(
                    f"{start:.2f}–{start + SPAN:.2f} m, {side}, level {level}, slope={slope:.6g},"
                    f" share={100 * share:.5f}%, RMS of panel means={1000 * tested:.6g}"
                )
                for key, (c, g, k, angular, step) in result.items():
                    changes = [abs(g / k - 1), abs(angular / c - 1), step / k]
                    maxima[key] = list(map(max, maxima.get(key, changes), changes))
                    label = start, side, key
                    change = ""
                    if label in previous:
                        change = f"  vs level {level - 1}={100 * (k / previous[label] - 1):+.4g}%"
                    previous[label] = k
                    print(
                        f"  {key} (3/7/15)={c * 1000:.6g}, {g * 1000:.6g}, {k * 1000:.6g}"
                        + "  changes="
                        + ", ".join(f"{100 * v:.4g}%" for v in changes)
                        + change
                    )
                if side == "plus":
                    for z in PROBES:
                        if start < z < start + SPAN:
                            row = values.pop((grid, side, z, 12))
                            value = row["hoop_Vm"]
                            if z in (8.125, 13.875):
                                prior = control[z]
                                if "hoop_quad_Vm" in prior:
                                    mismatch = abs(value / float(prior["hoop_quad_Vm"]) - 1) > 1e-6
                                else:
                                    mismatch = abs(value - float(prior["hoop_Vm"])) > float(
                                        prior["hoop_change_Vm"]
                                    )
                                if mismatch:
                                    raise ValueError("check the archived site observations")
                            u, d, near = phase(level, z)
                            signed = (row["cos"] * slope.conjugate()).real / abs(slope)
                            print(
                                f"  z={z} m, phase={u:.5f}, center={1000 * d:+.1f} mm, nearest={1000 * near:.1f} mm,"
                                f" hoop={1000 * value:.6g}, signed projection={1000 * signed:+.6g}"
                            )
    if values:
        raise ValueError("unexpected ring data")
    for key, changes in maxima.items():
        print(f"{key} maximum changes", ", ".join(f"{100 * v:.6g}%" for v in changes))


if __name__ == "__main__":
    main()
