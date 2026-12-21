"""Standard-library replay of the seam diagnostics and independent mesh controls."""

from argparse import ArgumentParser
from collections import defaultdict
from math import hypot, isfinite, log, sqrt
from pathlib import Path

from experiments.assembly.route.local import assess as prior

HERE = Path(__file__).resolve().parent
RADIUS = 0.001


def rms(values):
    return sqrt(sum(abs(v) ** 2 for v in values) / len(values))


def number(row, key):
    x = float(row[key])
    if not isfinite(x):
        raise ValueError(f"invalid {key}")
    return x


def phasor(row, key):
    return complex(number(row, key + "_re"), number(row, key + "_im"))


def read_case(folder, label):
    values = defaultdict(lambda: defaultdict(list))
    rows = prior.read(folder / f"{label}.csv")
    z = phasor(rows[0], "Z")
    if label != "mean":
        expected = prior.read(prior.TRACES / f"site-pec-{label}.csv")[0]
        if number(expected, "gap_m") != 0.05 or abs(z / phasor(expected, "Z") - 1) > 1e-7:
            raise ValueError("expected the saved 50 mm PEC case")
    for r in rows:
        if phasor(r, "Z") != z:
            raise ValueError("different solved cases in the same table")
        values[r["leg"], number(r, "start_m")][r["method"]].append(r)
    return values


def norms(rows):
    def average(key):
        if rows[0]["method"] == "stations":
            return number(rows[0], key)
        return sum(number(r, "length_m") * number(r, key) for r in rows) / prior.SPAN

    axial, hoop = sqrt(average("axial2")), sqrt(average("hoop2"))
    return axial, hoop, hypot(axial, hoop)


def panel_estimates(row, weights):
    length = number(row, "length_m")
    jumps = [number(row, k) for k in ("jump_mean2", "jump_first2", "jump_second2")]
    axial = RADIUS / length * sum(w * j for w, j in zip(weights, jumps, strict=True))
    hoop = length**2 / 12 * number(row, "slope2")
    return axial, hoop


def scores(rows, weights):
    def combine(quantity):
        return sqrt(sum(number(r, "length_m") * quantity(r) for r in rows) / prior.SPAN)

    axial = combine(lambda r: panel_estimates(r, weights)[0])
    hoop = combine(lambda r: panel_estimates(r, weights)[1])
    missing = combine(lambda r: number(r, "missing_axial2") + number(r, "missing_hoop2"))
    pair = combine(lambda r: number(r, "pair_axial2") + number(r, "pair_hoop2"))
    error = combine(lambda r: number(r, "hoop_error2"))
    core = combine(lambda r: number(r, "core2"))
    return axial, hoop, missing, pair, error, core


def guarded_bias(row, weights):
    retained = sum(panel_estimates(row, weights))
    omitted = number(row, "pair_axial2") + number(row, "pair_hoop2")
    measured = number(row, "axial2") + number(row, "hoop2")
    return 100 * (sqrt((retained + omitted) / measured) - 1)


def percent(actual, reference):
    return [100 * (x / y - 1) for x, y in zip(actual, reference, strict=True)]


def show(values, scale=1):
    return " ".join(f"{scale * x:.6g}" for x in values)


def inspect_areas(folder):
    profiles = prior.read(folder / "profile.csv")
    profile = {
        int(r["order"]): [number(r, k) for k in ("mean", "first", "second")] for r in profiles
    }
    weights = profile[128]
    print(
        "Static profile weights",
        show(weights),
        "change at 256 points (%)",
        show(percent(profile[256], weights)),
    )
    archived = prior.records(prior.HERE / "rings.csv")
    previous = {}
    maximum = {}
    estimates = defaultdict(list)
    impedances = {}
    reference = {}
    print("Span, leg, mesh. RMS in mV/m as axial, hoop, total. Changes in percent.")
    for label, level in {**prior.GRIDS, "mean": 1, "wire_angular": 2}.items():
        data = read_case(folder, label)
        for side in prior.SIDES if label in prior.GRIDS else ("plus",):
            for start in prior.STARTS:
                groups = data.pop((side, start))
                for name, rows in groups.items():
                    if name == "stations":
                        if len(rows) != 1:
                            raise ValueError("duplicate old stations")
                        continue
                    if len(rows) != level:
                        raise ValueError("incomplete panel record")
                    position = start
                    for i, r in enumerate(rows):
                        if int(r["panel"]) != i or abs(number(r, "lo_m") - position) > 1e-12:
                            raise ValueError("disjoint panels")
                        position += number(r, "length_m")
                    if abs(position - start - prior.SPAN) > 1e-12:
                        raise ValueError("incomplete span")
                key = "subtract" if label in prior.GRIDS else "angular_control"
                base = groups.pop(key)
                control = norms(base)
                if label in prior.GRIDS:
                    # The two independent six-angle sets interlace.
                    for row, shifted in zip(base, groups.pop("shifted"), strict=True):
                        for component in ("axial2", "hoop2", "core2", "hoop_error2"):
                            row[component] = (
                                number(row, component) + number(shifted, component)
                            ) / 2
                actual = norms(base)
                reference[label, side, start] = base
                axial, hoop, total = actual
                impedances[label] = phasor(base[0], "Z")
                az, ap, missing, pair, error, core = scores(base, weights)
                raw = hypot(az, ap)
                center, guarded = hypot(raw, missing), hypot(raw, pair)
                group = "m=2" if label in prior.GRIDS else label
                estimates[group, "span"].append(100 * (guarded / total - 1))
                estimates[group, "panel"].extend(guarded_bias(row, weights) for row in base)
                print(
                    f"{start} {side} {label}",
                    show(actual, 1000),
                    f"core share of axial²={100 * (core / axial) ** 2:.5g}%",
                )
                print(
                    "  predicted",
                    show((az, ap, raw), 1000),
                    "missing center/pair",
                    show((missing, pair), 1000),
                    "with pair",
                    show([guarded], 1000),
                    "bias without, center, pair (%)",
                    show(percent((raw, center, guarded), (total, total, total))),
                    f"hoop mismatch={100 * error / hoop:.5g}%",
                )
                if label in prior.GRIDS:
                    if (side, start) in previous:
                        print("  mesh change", show(percent(actual, previous[side, start])))
                    previous[side, start] = actual
                    old, *_ = prior.summary(archived, label, side, start)
                    old_values = tuple(old[k][2] for k in ("axial", "hoop", "both"))
                    station = norms(groups["stations"])
                    print(
                        "  prior sampling bias",
                        show(percent(station, control)),
                        "prior approach bias",
                        show(percent(old_values, station)),
                    )
                    if "graded" not in groups:
                        raise ValueError("missing independent rule")
                    errors = [abs(x) for x in percent(control, actual)]
                    maximum["angular"] = list(map(max, maximum.get("angular", errors), errors))
                for name, rows in groups.items():
                    if name == "stations":
                        continue
                    errors = [abs(x) for x in percent(norms(rows), control)]
                    maximum[name] = list(map(max, maximum.get(name, errors), errors))
        if data:
            raise ValueError("unexpected records")
    for name, errors in maximum.items():
        print(f"  max {name} change (%)", show(errors))
    for (group, key), values in estimates.items():
        print(f"  {group} {len(values)} {key} biases (%)", show([min(values), max(values)]))
    for low, high in (("mean", "wire_axial"), ("wire_angular", "fine")):
        print(f"  {low} to {high}, |ΔZ|={abs(impedances[high] - impedances[low]):.7g} Ω")
    inspect_lower(folder, weights, reference)
    inspect_sampling(folder, reference)


def inspect_lower(folder, weights, reference):
    print("Independent +y span 1.70–2.96 m crossing the lower support tip")
    for label, level in prior.GRIDS.items():
        archive = prior.read(folder / f"end-{label}.csv")
        rows = [r for r in archive if r["method"] == "lower_end"]
        control = [r for r in archive if r["method"] == "graded"]
        reference[label, "plus", 1.7] = rows
        if len(rows) != level or len(control) != level:
            raise ValueError("incomplete lower-end span")
        for i, row in enumerate(rows):
            if (
                abs(number(row, "lo_m") - 1.7 - i * prior.SPAN / level) > 1e-12
                or abs(number(row, "length_m") - prior.SPAN / level) > 1e-12
            ):
                raise ValueError("wrong lower-end panel")
        az, ap, _, pair, error, _ = scores(rows, weights)
        actual = norms(rows)
        estimate = hypot(az, ap, pair)
        print(
            label,
            "measured",
            show(actual, 1000),
            "graded change (%)",
            show(percent(norms(control), actual)),
            "predicted axial, hoop, guarded",
            show((az, ap, estimate), 1000),
            "bias (%)",
            show(percent([estimate], [actual[2]])),
            "panel biases (%)",
            show([guarded_bias(r, weights) for r in rows]),
            f"hoop mismatch={100 * error / actual[1]:.5g}%",
        )


def inspect_sampling(folder, reference):
    """Restore the missed squared ring profiles from the stored correction."""
    sampled = defaultdict(list)
    for label in (*prior.GRIDS, "mean", "wire_angular"):
        for r in prior.read(folder / f"sample-{label}.csv"):
            sampled[label, r["leg"], number(r, "start_m"), int(r["rings"])].append(r)
    maxima = {}
    differences = defaultdict(list)
    off_leg_check = []
    print("Sparse maximum absolute biases (%). Axial raw and corrected, hoop, total corrected.")
    for (label, side, start), base in reference.items():
        actual = norms(base)
        group = "lower" if start == 1.7 else "main" if label in prior.GRIDS else "omissions"
        totals = []
        for n in (2, 4, 8):
            rows = sampled.pop((label, side, start, n))
            values = [0.0] * 3
            for i, (r, b) in enumerate(zip(rows, base, strict=True)):
                if int(r["panel"]) != i:
                    raise ValueError("mismatched sparse comparison")
                for j, key in enumerate(("axial2", "hoop2", "add_axial2")):
                    values[j] += number(b, "length_m") / prior.SPAN * number(r, key)
                if n == 2:
                    for key in ("axial2", "hoop2"):
                        off_leg_check.append(
                            abs(sqrt(number(b, "pair_" + key)) - sqrt(number(r, "missing_" + key)))
                        )
            ez, ep, correction = values
            result = [sqrt(ez), sqrt(ez + correction), sqrt(ep), sqrt(ez + ep + correction)]
            errors = percent(result, [actual[0], *actual])
            totals.append(result[-1])
            absolute = [abs(v) for v in errors]
            maxima[group, n] = list(map(max, maxima.get((group, n), absolute), absolute))
        differences[group].append(100 * abs(totals[0] / totals[1] - 1))
        if group == "lower":
            print(label, "lower total biases (%)", show(percent(totals, [actual[2]] * 3)))
    if sampled:
        raise ValueError("unexpected sampling record")
    for (group, n), values in maxima.items():
        print(group, n, show(values))
    for group, v in differences.items():
        print(group, "two vs four rings, min/max (%)", show([min(v), max(v)]))
    print("Maximum omitted-mode RMS change on including straight body (V/m)", max(off_leg_check))
    if max(off_leg_check) > 1e-11:
        raise ValueError("the collinear panels contributed an unrepresented angular order")


def inspect_limits(folder):
    samples = defaultdict(list)
    for row in prior.read(folder / "seam.csv"):
        samples[round(number(row, "x_m"), 11), number(row, "h_m")].append(row)
    for rows in samples.values():
        if [int(r["angle"]) for r in rows] != list(range(6)):
            raise ValueError("incomplete angular trace")
    amplitude = rms([phasor(r, "A") for r in samples[0, 1e-4]])
    print(f"Log amplitude RMS={amplitude * 1000:.7g} mV/m")
    print(f"Leading term per decade={amplitude * 1000 * log(10):.7g} mV/m")
    print(
        "x, h (µm), axial and hoop RMS (mV/m), axial remainder / log amplitude, hoop change / log amplitude"
    )
    exterior = []
    for (x, h), rows in samples.items():
        if h:
            for r in rows:
                for key in ("axial", "hoop"):
                    exterior.append(abs(phasor(r, key) - phasor(r, key + "_air")))
        if abs(x) > 1e-3:
            continue
        suffix = "_air" if h else ""

        def remainder(r):
            d = hypot(number(r, "x_m"), h)
            return (
                phasor(r, "axial" + suffix) - phasor(r, "A") * log(8 * RADIUS / d) - phasor(r, "B")
            )

        ez, ep = (rms([phasor(r, k + suffix) for r in rows]) for k in ("axial", "hoop"))
        errz = rms([remainder(r) for r in rows]) / amplitude
        errp = rms([phasor(r, "hoop" + suffix) - phasor(r, "hoop_limit") for r in rows]) / amplitude
        print(" ", show((1e6 * x, 1e6 * h, 1000 * ez, 1000 * ep, errz, errp)))
    print("Maximum complex discrepancy with exterior integral (V/m)", max(exterior))
    for h1, h2 in ((1e-4, 1e-5), (1e-5, 1e-6), (1e-6, 1e-7), (1e-7, 1e-8)):
        slope_error = [
            (phasor(b, "axial_air") - phasor(a, "axial_air")) / log(10) - phasor(a, "A")
            for a, b in zip(samples[0, h1], samples[0, h2], strict=True)
        ]
        print(f"Exterior log slope to {h2:g} m, relative error {rms(slope_error) / amplitude:.7g}")
    for key in ("axial", "hoop"):
        rows = [samples[-0.005, h] for h in (1e-5, 5e-6, 2.5e-6, 0)]
        difference = [
            (phasor(a, key + "_air") - 6 * phasor(b, key + "_air") + 8 * phasor(c, key + "_air"))
            / 3
            - phasor(d, key)
            for a, b, c, d in zip(*rows, strict=True)
        ]
        print(
            f"At 5 mm from the cut, {key} quadratic extrapolation RMS error {rms(difference):.6g} V/m"
        )


def main():
    p = ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path, nargs="?", default=HERE / "evidence")
    path = p.parse_args().folder
    inspect_areas(path)
    inspect_limits(path)


if __name__ == "__main__":
    main()
