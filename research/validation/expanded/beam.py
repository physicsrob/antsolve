"""Rolly et al. field patterns. Keep the printed radius and the dB color map separate."""

import csv
from io import StringIO
from math import log10
from statistics import mean

from ..paired.native import rows
from ..paired.report import require, table
from .engines import HERE, WIRES
from .results import compare
from .sphere import ANGLES, CASES, FREQUENCIES, GAPS

SOURCE = "Rolly et al."
TARGET = HERE / "sphere-map.csv"
BARE = "control: dipole only, sphere omitted"
BIN_DB = 15 / 64


def traces():
    """Each angle receives equal weight, including regions with two measurements."""
    data = table(HERE / "polar.csv", "MHz", "angle")
    for f in FREQUENCIES:
        for a in ANGLES:
            r = data[str(f), str(a)]
            blue = [float(t) for t in (r["blue_a"], r["blue_b"]) if t]
            require(blue and 0 < min(blue) <= max(blue) < 1.01, r)
            yield f, a, mean(blue), float(r["theory"])


def models():
    """Peak-normalized field amplitude for each published angle."""
    series = {}
    for f in FREQUENCIES:
        for name, cases in (
            (f"sphere-{f}", CASES),
            (f"gaps-{f}", GAPS),
            *([("sphere-high", ("high-fine",))] if f == 8700 else []),
        ):
            data = table(HERE / f"{name}.csv", "case", "angle")
            require(len(data) == len(cases) * len(ANGLES), name)
            for case in cases:
                for a in ANGLES:
                    r = data[case, str(a)]
                    require(int(r["MHz"]) == f and float(r["out_of_plane"]) < 1e-9, r)
                    p = float(r["accepted_W"])
                    ratio = float(r["radiated_W"]) / p
                    require(p > 0 and 0 < ratio <= 1.0001, r)
                    if case != "loss":
                        require(abs(1 - ratio) < 1e-4, r)
                    field = float(r["normalized_E"])
                    require(0 <= field <= 1, r)
                    series[f, a, case] = field
    for r in rows(HERE / "sphere-native.csv"):
        f, a, s = int(r["MHz"]), int(r["angle"]), r["solver"]
        require(
            (f, a, s) not in series and s in WIRES and f in FREQUENCIES and a in ANGLES,
            r,
        )
        require((float(r["dBi"]) == -999.99) == (a in (90, 270)), r)
        series[f, a, s] = (
            0.0 if float(r["dBi"]) == -999.99 else float(r["normalized_E"])
        )
    return series


def patterns():
    data = models()
    for f, a, measured, published in traces():
        yield compare(
            SOURCE,
            f"{f} MHz, 10 mm, {a} deg",
            "Polar radius (power interpretation)",
            "fraction of peak",
            measured,
            *(data[f, a, solver] ** 2 for solver in WIRES),
            data[f, a, "fine"] ** 2,
            metal=BARE,
            default_model="round dipole with dielectric sphere",
            published=published,
            method="point source and 20 multipoles (Fig. 3)",
        )


def db(magnitude, factor=20):
    """Limit to the visible dynamic range of Fig. 2."""
    return max(-15.0, factor * log10(max(magnitude, 1e-12)))


def shade(index):
    """Midpoint of the color bin in the displayed range."""
    require(0 <= index <= 63, index)
    return -(index + 0.5) * BIN_DB


def map_data():
    data = models()
    raw = table(HERE / "map.csv", "MHz", "gap_mm", "angle")
    for f in FREQUENCIES:
        for gap in (5, 10, 20):
            model = "fine" if gap == 10 else f"gap{gap}-8"
            for a in range(0, 181, 10):
                obs = raw[str(f), str(gap), str(a)]
                lab, pub = int(obs["measurement_bin"]), int(obs["theory_bin"])
                y = data[f, a, model]
                yield dict(
                    MHz=f,
                    gap_mm=gap,
                    angle=a,
                    measured_dB=shade(lab),
                    measured_floor=lab == 63,
                    nec2_omitted_dB=db(data[f, a, "nec2"]),
                    opennec_omitted_dB=db(data[f, a, "opennec"]),
                    default_dB=db(y),
                    default_floor=y**2 < 10**-1.5,
                    authors_dB=shade(pub),
                    authors_floor=pub == 63,
                )


def csv_text():
    out = StringIO()
    series = list(map_data())
    writer = csv.DictWriter(out, fieldnames=list(series[0]), lineterminator="\n")
    writer.writeheader()
    for row in series:
        writer.writerow(
            {k: f"{v:.4f}" if k.endswith("_dB") else v for k, v in row.items()}
        )
    return out.getvalue()


def check_scales(polar, panels):
    """Test both possible radial scales against two independent comparisons."""
    point = table(HERE / "mie.csv", "MHz", "angle")
    drawn = {(f, a): (blue, red) for f, a, blue, red in polar}
    scaled = []
    for exponent in (1, 2):
        calc = [
            abs(r - float(point[str(f), str(a)]["normalized_E"]) ** exponent)
            for (f, a), (_, r) in drawn.items()
        ]
        distances = []
        for i, k in enumerate(("measured_dB", "authors_dB")):
            error = [
                abs(p[k] - db(drawn[p["MHz"], p["angle"]][i], 20 / exponent))
                for p in panels
                if p["gap_mm"] == 10
            ]
            require(len(error) == 38, k)
            distances.append(mean(error))
        scaled.append((mean(calc), *distances))
        print(
            "Polar exponent",
            exponent,
            "Mie error, measured and theory map discrepancies (dB)",
            *(round(v, 4) for v in scaled[-1]),
        )
    require(
        all(pwr < amp / 5 for amp, pwr in zip(*scaled, strict=True)),
        "polar calibration",
    )


def check():
    data = models()
    polar = list(traces())
    panels = list(map_data())
    require(len(polar) == 72 and len(panels) == 114, "sphere samples")
    check_scales(polar, panels)
    for f in FREQUENCIES:
        obs = [(a, y) for ff, a, y, _ in polar if ff == f]
        expected = 0 if f == 8700 else 180
        require(
            max(obs, key=lambda item: item[1])[0] == expected
            and max(ANGLES, key=lambda a: data[f, a, "fine"]) == expected,
            "sphere direction at nominal permittivity",
        )
        for exponent in (1, 2):
            print(
                f,
                "power" if exponent == 2 else "field",
                "radius MAE, NEC-2 bare, OpenNEC bare, Antsolve",
                *(
                    round(
                        mean(abs(data[f, a, name] ** exponent - y) for a, y in obs), 4
                    )
                    for name in ("nec2", "opennec", "fine")
                ),
            )
        for gap in (5, 10, 20):
            series = [p for p in panels if p["MHz"] == f and p["gap_mm"] == gap]
            keys = (
                "measured_dB",
                "nec2_omitted_dB",
                "opennec_omitted_dB",
                "default_dB",
                "authors_dB",
            )
            require(len(series) == 19, gap)
            ratios = [series[0][k] - series[-1][k] for k in keys]
            require(ratios[1] == ratios[2] == 0, "bare dipole must be symmetric")
            fine, medium = (
                ("fine", "medium") if gap == 10 else (f"gap{gap}-8", f"gap{gap}-6")
            )
            movement = max(abs(data[f, a, fine] - data[f, a, medium]) for a in ANGLES)
            require(movement < 0.01, "sphere mesh movement")
            print(
                f,
                gap,
                "mm, displayed F/B, measured and models",
                *(round(v, 3) for v in ratios),
                "map MAE dB",
                *(
                    round(mean(abs(p[k] - p["measured_dB"]) for p in series), 3)
                    for k in keys[1:]
                ),
                "peak-normalized mesh change",
                round(movement, 6),
            )
    require(
        max(abs(data[8700, a, "high"] - data[8700, a, "high-fine"]) for a in ANGLES)
        < 0.01,
        "high-permittivity mesh check",
    )
    for case in ("high", "high-fine"):
        r = rows(HERE / ("sphere-8700.csv" if case == "high" else "sphere-high.csv"))
        angles = {d["peak_angle"] for d in r if d["case"] == case}
        require(len(angles) == 1 and angles <= {"62", "298"}, case)
