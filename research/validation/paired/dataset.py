"""Join the primary measurement and prediction pairs in one portable CSV."""

from argparse import ArgumentParser
import csv
from io import StringIO
import math

from experiments.lab.bench.check import reflection
from ..loop.read import landmark, read
from ..yagi.sector import measurements
from .native import HERE, ROOT, rows
from .report import (
    DATA,
    box_data,
    line_observations,
    ohms,
    require,
    site_data,
    table,
    tube_series,
    value,
)

TARGET = HERE / "comparisons.csv"


def arrays():
    gains = ROOT / "compatibility/validation/evidence/nbs.csv"
    dx, default = (
        table(gains, "elements", scenario="nominal", solver=s)
        for s in ("nec2", "default")
    )
    actual = dict(measurements())
    historical = table(HERE / "yagi.csv", "elements")
    cuts = table(DATA / "yagi/sector.csv", "elements", "plane")
    for (n,), r in dx.items():
        start = ("NBS TN 688", f"{n} elements, 400 MHz")
        for measure, key, obs in (
            ("Forward gain relative to folded dipole", "relative_dBd", "NBS_dBd"),
            ("Front to back", "front_back_db", "NBS_front_back_db"),
        ):
            if r[obs]:
                yield (
                    *start,
                    measure,
                    "dB",
                    "wire",
                    float(r[obs]),
                    float(r[key]),
                    float(default[n,][key]),
                )
        for plane in ("H", "E"):
            yield (
                *start,
                f"Rear rejection {plane} plane",
                "dB",
                "wire",
                min(actual[int(n), plane]),
                float(historical[n,][plane + "_dB"]),
                float(cuts[n, plane]["rejection_dB"]),
            )


def primary():
    yield from arrays()
    truth, runs = site_data()
    for k, loss in truth.items():
        f, p, d = k
        yield (
            "NBS TN 1089",
            f"{f} MHz, {p.upper()}, {d} m",
            "Minimum loss",
            "dB",
            "wire graded",
            loss,
            runs["dx", "graded"][k],
            runs["default", "graded"][k],
        )
    media = table(HERE / "medium.csv", "medium", "case", "solver", mesh="graded")
    for medium, source, data in (
        (
            "vertical",
            "N6LF QEX 2009",
            table(DATA / "radials/results.csv", "height_in", case="nominal"),
        ),
        (
            "liquid",
            "SPEAG 2013",
            table(DATA / "liquid/measurements.csv", "MHz", "liquid"),
        ),
    ):
        for k, r in data.items():
            name = "-".join(k)
            dx, new = (ohms(media[medium, name, s]) for s in ("dx", "default"))
            if medium == "vertical":
                setup, obs = (
                    f"7.2 MHz, {k[0]} inches",
                    value(r, "read_R_ohm", "read_X_ohm"),
                )
            else:
                setup, obs = f"{k[0]} MHz, {k[1]}", ohms(r)
            yield (source, setup, "Feed impedance", "ohm", "wire graded", obs, dx, new)
    truth, native, variants = box_data()
    for k, obs in truth.items():
        yield (
            "Bhattacharya et al. via Burke",
            f"{k[0]}, {k[1]} MHz",
            "Feed admittance",
            "mS",
            "wire and patches",
            obs,
            native[k],
            variants["11", "8", "7.5"]["default"][k],
        )
    line = table(HERE / "feeder.csv", "beta_h", "solver", leg="36")
    circles = tube_series()
    for r in line_observations():
        h = r["station"]
        head = (
            "Iizuka and King",
            f"833.33 MHz, beta h = {h} rad",
            "Terminal reflection",
            "ratio",
        )
        g = reflection(r["observed"])
        a, b = (
            value(line[str(h), s], "gamma_re", "gamma_im") for s in ("dx", "default")
        )
        yield (*head, "wire", g, a, b)
        for order in (0, 3):
            yield (*head, f"tube m={order}", g, None, circles[order][h])
    r1 = table(HERE / "hertel.csv", "MHz")
    r2 = table(DATA / "dipole/predicted.csv", "MHz", pins="1", factor="1")
    for k, r in table(DATA / "dipole/measured.csv", "MHz").items():
        head = ("Hertel", k[0] + " MHz")
        yield (
            *head,
            "Feed impedance",
            "ohm",
            "wire",
            ohms(r),
            ohms(r1[k]),
            ohms(r2[k]),
        )
        yield (
            *head,
            "Broadside gain",
            "linear",
            "wire",
            float(r["G"]),
            10 ** (float(r1[k]["G_y_dBi"]) / 10),
            float(r2[k]["G_y"]),
        )


def additions():
    dots = read()
    last = {
        (r["load"], r["mesh"]): float(r["perimeter_over_wavelength"])
        for r in rows(DATA / "loop/solves.csv")
    }
    for load in ("ptfe", "high"):
        measured = landmark(dots[load]) / landmark(dots["empty"]) - 1
        predicted = last[load, "fine"] / last["empty", "medium"] - 1
        yield (
            "Tulyathan",
            load,
            "Resonance shift",
            "percent",
            "strip and block",
            100 * measured,
            None,
            100 * predicted,
        )
    for r in rows(DATA / "loop/samples.csv"):
        x = float(r["perimeter_over_wavelength"])
        yield (
            "Tulyathan",
            f"{r['load']}, perimeter/wavelength {x:.6f}",
            r["plot"],
            "mS",
            "strip" if r["load"] == "empty" else "strip and block",
            float(r["read_mS"]),
            None,
            float(r[r["plot"] + "_mS"]),
        )
    for r in rows(ROOT / "experiments/lab/eight/ordinates.csv"):
        yield (
            "Peters and Richmond",
            "length/wavelength " + r["x"],
            r["component"],
            "mS",
            "coated dipole",
            float(r["read_mS"]),
            None,
            float(r["direct_mS"]),
        )


def csv_text():
    out = StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(
        [
            "source",
            "case",
            "quantity",
            "unit",
            "default_model",
            "measured_re",
            "measured_im",
            "nec2_re",
            "nec2_im",
            "default_re",
            "default_im",
            "nec2_abs_error",
            "default_abs_error",
        ]
    )
    seen = set()
    for *label, obs, dx, default in (*primary(), *additions()):
        require(tuple(label) not in seen, label)
        seen.add(tuple(label))
        values = []
        for z in (obs, dx, default):
            if z is None:
                values.extend([None, None])
            else:
                values.extend([z.real, z.imag if isinstance(z, complex) else None])
        values.extend([abs(dx - obs) if dx is not None else None, abs(default - obs)])
        require(all(x is None or math.isfinite(x) for x in values), label)
        writer.writerow([*label, *["" if x is None else f"{x:.10g}" for x in values]])
    return out.getvalue()


def check(write=False):
    data = csv_text()
    if write:
        TARGET.write_text(data, encoding="utf-8")
    require(TARGET.read_text(encoding="utf-8") == data, "stale comparisons.csv")
    print(f"{data.count(chr(10)) - 1} rows matched to measurements and predictions")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    check(p.parse_args().write)
