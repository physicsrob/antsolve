"""Replay the line, measurement and fixture checks with the standard library."""

from argparse import ArgumentParser
import csv
from itertools import product
from math import exp, isfinite, log
from pathlib import Path
from statistics import mean

from ..bond import check as bond
from .distance import bounds, can_delay, distance, required

HERE = Path(__file__).resolve().parent
PLACES = ("center", "corner")
FREQ = (1060, 1120, 1140, 1160, 1180, 1200, 1280, 1340)
STATIONS = (1100, 1200, 1300, 1400)
TRIALS = ("step", "length", "plate", "mesh")


def records(path, fields, expected, compare=()):
    """Require one finite row per key. Verify fresh solves against the archive."""
    with path.open() as f:
        data = {}
        for item in csv.DictReader(f):
            key = tuple(item[k] if k in {"case", "position"} else int(item[k]) for k in fields)
            if key in data:
                raise ValueError(f"duplicate {key} in {path.name}")
            row = {k: float(v) for k, v in item.items() if k not in fields and v != ""}
            if not all(isfinite(v) for v in row.values()):
                raise ValueError(f"nonfinite value at {key} in {path.name}")
            data[key] = row
    missing = set(expected) ^ set(data)
    if missing:
        raise ValueError(f"unexpected or missing rows {missing} in {path.name}")
    if compare and path.parent.resolve() != HERE:
        saved = records(HERE / path.name, fields, data)
        for key, row in data.items():
            for name in compare:
                if abs(row[name] - saved[key][name]) > 1e-4:
                    raise ValueError(f"{path.name} at {key}: {name} does not reproduce")
    return data


def admittance(r, prefix=""):
    y = complex(r[prefix + "G_mS"], r[prefix + "B_mS"])
    if y.real <= 0:
        raise ValueError(f"nonpositive conductance {y}")
    return y


def _maximum(r, name, limit):
    if not 0 <= r[name] < limit:
        raise ValueError(f"unexpected {name} = {r[name]}")


def _energy(r, *, matrix=True):
    if r["unknowns"] <= 0 or not r["unknowns"].is_integer():
        raise ValueError("expected a positive count of edge currents")
    _maximum(r, "balance", 1e-5)
    _maximum(r, "residual", 1e-9)
    if matrix:
        # The two internal voltage bands couple to the same TEM wave.
        # The nearly dark combination may straddle zero at roundoff.
        if r["min_G_mS"] < -1e-8:
            raise ValueError("negative conductance mode")
        _maximum(r, "exchange_S", 1e-10)


def _line(r, drive, *, matrix=True):
    _energy(r, matrix=matrix)
    _maximum(r, "line", 0.002)
    _maximum(r, "fit", 1e-4)
    _maximum(r, "window_mS", 0.01)
    if not 0 <= drive < 0.01:
        raise ValueError("line estimate depends on internal source")


def line_records(path, expected):
    data = records(
        path,
        ("position", "mhz", "case"),
        expected,
        ("unknowns", "G_mS", "B_mS", "narrow_G_mS", "narrow_B_mS"),
    )
    for key, r in data.items():
        if r["accepted_mW"] <= 0 or not 49.9 < r["z0"] < 50.0:
            raise ValueError(f"unexpected power or TEM impedance at {key}")
        _line(r, abs(admittance(r) - admittance(r, "narrow_")))
        place, _, test = key
        if test == "nominal" and place in PLACES:
            if r["unknowns"] != {"center": 560, "corner": 2525}[place]:
                raise ValueError(f"unexpected number of edge currents at {key}")
    return data


def read_sweep(folder):
    data = line_records(folder / "sweep.csv", product(PLACES, FREQ, ("nominal",)))
    return {(p, f): admittance(r) for (p, f, _), r in data.items()}


def tests(meas, pred, radius):
    """Count individual exclusions of a delay and pairs excluding one passive input."""
    delay = [k for k in meas if not can_delay(meas[k], pred[k], radius)]
    attenuating = [
        k for k in delay if bounds(meas[k], 20, radius, second=0)[0] > distance(pred[k], 20)
    ]
    passive = []
    for f in FREQ:
        lo, _ = bounds(meas["center", f], meas["corner", f], radius)
        if distance(pred["center", f], pred["corner", f]) < lo:
            passive.append(f)
    return delay, attenuating, passive


def readings(folder, pdf=None):
    data = records(folder / "readings.csv", ("position", "mhz"), product(PLACES, STATIONS))
    first = {k: admittance(r, "burke_") for k, r in data.items()}
    second = {k: admittance(r, "molina_") for k, r in data.items()}
    primary = bond.reference()
    for p in PLACES:
        if primary[p, 1200][0] != first[p, 1200]:
            raise ValueError("inconsistent replot at 1200 MHz")
    if pdf:
        from compatibility.validation import box_points

        samples = []
        offsets = []
        for axes, curve in zip(box_points.AXES, box_points.read_traces(pdf), strict=True):
            left, right, low, high, g0, g1 = axes
            column = {}
            for x, y in curve:
                f = 1000 + 1000 * (x - left) / (right - left)
                if round(f) in (*STATIONS, *FREQ):
                    if round(f) in column or abs(f - round(f)) >= 0.5:
                        raise ValueError("ambiguous station")
                    column[round(f)] = round(g0 + (g1 - g0) * (y - low) / (high - low), 1)
                    offsets.append((round(f), f - round(f)))
            samples.append(column)
        combined = {**first, **{k: v[0] for k, v in primary.items()}}
        for (p, f), y in combined.items():
            i = 2 * PLACES.index(p)
            if complex(samples[i][f], samples[i + 1][f]) != y:
                raise ValueError(f"replot differs from CSV at {p} {f}")
        print("Largest unsigned graph vertex offset, MHz", max(abs(d) for _, d in offsets))
        print(
            "1140 MHz vertex offsets, center G, B and corner G, B",
            [d for f, d in offsets if f == 1140],
        )
    return first, second


def margins(meas, pred, numerical=(0.0, 0.0)):
    """Smallest experimental allowance left after widening each predicted value."""
    a, b = meas
    _, d = bounds(*pred, *numerical)

    def margin(y, x, width):
        lo, hi = bounds(x, 20.0, width, second=0.0)

        def overlap(tol):
            a, b = bounds(y, 20.0, tol, second=0.0)
            return a <= hi and b >= lo

        return required(overlap, y.real)

    delays = [margin(*row) for row in zip(meas, pred, numerical, strict=True)]
    common = required(lambda tol: bounds(a, b, tol)[0] <= d, min(a.real, b.real))
    return (*delays, common)


def errors(reading, prediction):
    """One pair, three representations. Y is in mS and Z is in ohms."""
    dz = 1000 / prediction - 1000 / reading
    return (
        abs(prediction - reading),
        abs(dz),
        abs((20 - prediction) / (20 + prediction) - (20 - reading) / (20 + reading)),
    )


def magnetic_step(mhz, height_mm, ratio):
    """Local extra series X (physical ohms) of the annulus around a pin."""
    mu = 376.73 / 299.8e6
    return mhz * 1e6 * mu * height_mm * 1e-3 * log(ratio)


def compare(folder, pdf=None):
    first, second = readings(HERE, pdf)
    print("Transcriptions, component differences in mS, then pair distances")
    for f in STATIONS:
        print(
            f,
            *[f"{first[p, f] - second[p, f]:.3f}" for p in PLACES],
            *[
                f"{distance(table['center', f], table['corner', f]):.5f}"
                for table in (first, second)
            ],
        )
    meas = {k: v[0] for k, v in bond.reference().items()}
    base = bond.read(HERE.parent / "bond/sweep.csv", {"finite"})
    band = {(p, f): y[0] for (p, f, _), y in base.items()}
    coax = read_sweep(folder)
    print("MHz    measured    band   coax   lower bounds at ±0.05, 0.5 and 1 mS")
    for f in FREQ:
        print(
            f,
            *[f"{distance(d['center', f], d['corner', f]):.5f}" for d in (meas, band, coax)],
            *[
                f"{bounds(meas['center', f], meas['corner', f], a)[0]:.5f}"
                for a in (0.05, 0.5, 1.0)
            ],
        )
    for name, pred in (("band", band), ("coax", coax)):
        for p in (*PLACES, "both"):
            keys = [k for k in meas if p == "both" or k[0] == p]
            y, z, g = map(mean, zip(*(errors(meas[k], pred[k]) for k in keys)))
            print(f"{name} {p} MAE {y:.5f} mS {z:.5f} ohm {g:.5f} reflection")
            if p != "both":
                k = (p, 1140)
                print(
                    "  1140 MHz  measured",
                    1000 / meas[k],
                    "predicted",
                    1000 / pred[k],
                    "ohm   errors",
                    errors(meas[k], pred[k]),
                )
        for a in (0.0, 0.05, 0.5, 1.0):
            delays, attenuating, passive = tests(meas, pred, a)
            print(
                f"{name} ±{a:g} mS, unmatched by delay {len(delays)}/16, "
                f"by a passive matched line {len(attenuating)}/16, "
                f"by any common passive fixture {len(passive)}/8 {passive}"
            )
    print("MHz   centered error   offset error   difference in |Gamma|")
    for f in FREQ:
        keys = [(p, f) for p in PLACES]
        print(
            f,
            *[f"{coax[k] - meas[k]:.3f}" for k in keys],
            *[f"{distance(coax[k], 20) - distance(meas[k], 20):+.5f}" for k in keys],
        )
    print(
        "Min component changes (mS) for 50 ohm delays at center, corner, then common passive pair"
    )
    for f in FREQ:
        m = margins(tuple(meas[p, f] for p in PLACES), tuple(coax[p, f] for p in PLACES))
        print(f, *[f"{x:.5f}" if x is not None else "outside domain" for x in m])
    return coax


def controls(folder, coax):
    samples = records(
        folder / "band.csv",
        ("position", "cap"),
        product(PLACES, (0, 1)),
        ("unknowns", *(f"{part}{n}" for part, n in product("GB", (1, 2, 4, 8)))),
    )
    for (p, cap), r in samples.items():
        _energy(r)
        _maximum(r, "weight", 1e-12)
        widths = [complex(r[f"G{n}"], r[f"B{n}"]) for n in (1, 2, 4, 8)]
        if min(y.real for y in widths) <= 0:
            raise ValueError("negative conductance")
        print(f"{p}, cap={cap}, 1.875 to 15 mm drives", *[f"{y:.4f}" for y in widths])
    keys = list(product(PLACES, (1140,), TRIALS)) + [("disk", 1140, k) for k in ("nominal", "mesh")]
    data = line_records(folder / "controls.csv", keys)
    axis = records(folder / "axis.csv", ("level",), [(1,), (2,)], ("G_mS", "B_mS"))
    for r in axis.values():
        _maximum(r, "residual", 1e-4)
        _maximum(r, "balance", 1e-3)
    print("Local magnetic estimate for pin, physical ohms", magnetic_step(1140, 1.6, 2))
    for (p, f, case), r in data.items():
        base = admittance(axis[2,]) if p == "disk" else coax[p, f]
        y = admittance(r)
        print(f"{p} {case} {y:.5f} mS   delta {y - base:.5f} mS   magnitude {abs(y - base):.5f}")
        print(f"    impedance shift {1000 / y - 1000 / base:.5f} ohm")
    meas = tuple(bond.reference()[p, 1140][0] for p in PLACES)
    for mode in TRIALS:
        yc, yo = (admittance(data[p, 1140, mode]) for p in PLACES)
        print(f"{mode} D = {distance(yc, yo):.6f}", margins(meas, (yc, yo)))
    nominal = tuple(coax[p, 1140] for p in PLACES)
    shift = [admittance(data[p, 1140, "mesh"]) - coax[p, 1140] for p in PLACES]
    widths = tuple(max(abs(d.real), abs(d.imag)) for d in shift)
    print(
        "Mesh sensitivity ±mS, D range, remaining measurement margins",
        widths,
        bounds(*nominal, *widths),
        margins(meas, nominal, widths),
    )
    return data


def zero_resistances(z):
    """Possible real equivalent-dipole Ω under arbitrary 50 Ω delay on a monopole."""
    rho = distance(z, 100.0)
    r = 100.0 * (1 - rho) / (1 + rho)
    return r, 10000.0 / r


def york(folder):
    cases = ("band", "coax", "cap", "disk")
    compare = ("unknowns", "R_ohm", "X_ohm")
    archive = records(
        folder / "york.csv", ("height_mm", "case"), product((74, 295), cases), compare
    )
    old = {int(r["height_mm"]): r for r in bond.rows(HERE.parent / "square/predictions.csv")}
    measured = {int(r["height_mm"]): r for r in bond.rows(HERE.parent / "york/table.csv")}
    axial = {
        int(r["station"]): r for r in bond.rows(HERE.parent / "coaxial/york.csv") if r["screen_m"]
    }

    def z(r):
        return complex(float(r["R_ohm"]), float(r["X_ohm"]))

    for h in (74, 295):
        origin = complex(float(old[h]["image_R_ohm"]), float(old[h]["image_X_ohm"]))
        stations = [archive[h, k] for k in cases]
        for case, r in zip(cases, stations, strict=True):
            if not (
                r["R_ohm"] > 0
                and r["mhz"] == float(old[h]["MHz"]) == float(measured[h]["MHz"])
                and abs(r["span_mm"] - float(old[h]["span_mm"])) < 1e-9
            ):
                raise ValueError("unexpected York frequency, width or resistance")
            if case == "band":
                _energy(r, matrix=False)
                _maximum(r, "reciprocity", 1e-6)
                if r["unknowns"] != int(old[h]["unknowns"]):
                    raise ValueError("unexpected square mesh")
            else:
                _line(r, r["drive_mS"], matrix=False)
        values = [origin, *map(z, stations), 2 * z(axial[h])]
        print(h, "mm, prior, band, coax, cap, disk, axial", *[f"{v:.4f}" for v in values])
        print("successive changes", *[f"{b - a:.4f}" for a, b in zip(values, values[1:])])
        print(
            "equivalent R at X=0, measured",
            measured[h]["measured_image_R_ohm"],
            "possible with matched delay on open coax",
            *zero_resistances(values[2]),
        )
    pins = records(
        folder / "pins.csv", ("height_mm", "case"), [(74, "pin1"), (74, "pin2")], compare
    )
    pins.update(records(folder / "refined.csv", ("height_mm", "case"), [(74, "refined")], compare))
    flush = archive[74, "coax"]
    for name, n, cuts in (("pin1", 1, 40), ("pin2", 2, 40), ("refined", 2, 80)):
        r = pins[74, name]
        if not (
            r["mhz"] == flush["mhz"]
            and r["span_mm"] == flush["span_mm"]
            and r["R_ohm"] > 0
            and r["pin_mm"] == 3.175 / 4
            and abs(r["wall_mm"] - r["pin_mm"] * exp(50 / 60)) < 1e-9
            and r["shoulder_mm"] == n * 3.175
            and r["line_cuts"] == cuts
        ):
            raise ValueError("unexpected 74 mm transition")
        _line(r, r["drive_mS"])
        print(
            "Local magnetic estimate, equivalent ohms",
            2 * magnetic_step(r["mhz"], r["shoulder_mm"], 4),
        )
        print(
            name,
            "shoulder",
            r["shoulder_mm"],
            "mm",
            z(r),
            "change",
            z(r) - z(flush),
            "possible R under matched delay",
            *zero_resistances(z(r)),
        )
    change = z(pins[74, "refined"]) - z(pins[74, "pin2"])
    print("local refinement change, equivalent ohms", change, "magnitude", abs(change))
    return archive


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, nargs="?", default=HERE)
    parser.add_argument("--pdf", type=Path)
    args = parser.parse_args()
    predictions = compare(args.folder, args.pdf)
    controls(args.folder, predictions)
    york(args.folder)


if __name__ == "__main__":
    main()
