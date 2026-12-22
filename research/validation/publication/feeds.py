"""A second feed model for the same sixteen readings of the rod on a box."""

from statistics import mean

from ..feedstudy.check import HERE, read_sweep
from .data import box, box_url, read
from .layout import (
    anchor,
    both,
    exp,
    info,
    internal,
    note,
    para,
    raw,
    render,
    score,
    scores,
    series,
    table,
    vs,
)

models = ["NEC-2", "OpenNEC", "Antsolve band", "Antsolve coax"]
coax = read_sweep(HERE)
molina = (
    "https://upload.wikimedia.org/wikipedia/commons/0/04/"
    "Numerical_electromagnetic_models_of_cube-shaped_boxes_an_initial_investigation"
    "_for_near-field_prediction_of_HF_shipboard_environments_%28IA_numericalelectro00moli%29.pdf#page=31"
)
murray = "https://livrepository.liverpool.ac.uk/3175112/1/DX180633.pdf#page=150"


def collect():
    data = {}
    for r in box:
        where, freq, unit = r["case"].split()
        key = where.rstrip(","), int(freq)
        assert unit == "MHz" and key not in data
        data[key] = vs(r) + [coax[key]]
    assert data.keys() == coax.keys()
    return data


stations = collect()


def comparison():
    for (place, f), (measured, *predictions) in stations.items():
        for name, y in zip(
            ("nec2", "opennec", "default_band", "default_coax"), predictions, strict=True
        ):
            z, actual = 1000 / y, 1000 / measured
            yield dict(
                position="center" if place == "center" else "offset",
                MHz=f,
                model=name,
                measured_G_mS=measured.real,
                measured_B_mS=measured.imag,
                G_mS=y.real,
                B_mS=y.imag,
                error_mS=abs(y - measured),
                measured_R_ohm=actual.real,
                measured_X_ohm=actual.imag,
                R_ohm=z.real,
                X_ohm=z.imag,
                error_ohm=abs(z - actual),
            )


def readings(frequency=None):
    rows = []
    for (place, mhz), ys in stations.items():
        if frequency and frequency != mhz:
            continue
        label = "Center" if place == "center" else "Offset"
        rows.append(series(label if frequency else [label, str(mhz)], ys))
    heading = "At 1140 MHz, mS" if frequency else ["Mount", "MHz"]
    return raw(heading, rows, "dense split-box", models)


def statistics():
    values = list(comparison())
    rows = []
    for field, unit in (("error_mS", "mS"), ("error_ohm", "Ω")):
        for place in ("center", "offset", "both"):
            group = [v for v in values if place == "both" or v["position"] == place]
            means = [mean(v[field] for v in group[i::4]) for i in range(4)]
            rows.append(score(f"{place.capitalize()}, {unit}", means))
    return scores("Mean absolute error", rows, "dense box-errors", models)


def band_check():
    trials = {(r["position"], int(r["cap"])): r for r in read("../feedstudy/band.csv")}

    def band(place, capped):
        r = trials[place, capped]
        return complex(float(r["G4"]), float(r["B4"]))

    return table(
        ["Center or offset, mS", "Measured", "Band, open tip", "Band, cap", "Coax, cap"],
        [
            info(
                "Center" if p == "center" else "Offset",
                render(stations[p, 1140][0]),
                render(band(p, 0)),
                render(band(p, 1)),
                render(coax[p, 1140]),
            )
            for p in ("center", "corner")
        ],
        "dense",
    )


def box_feed():
    return exp(
        24,
        "Experiment 08 &nbsp; / &nbsp; Feed comparison",
        "Monopole on a box with a coaxial feed",
        para(
            "Use the same sixteen admittances as the "
            + internal("rod on the 100 mm cube", 9)
            + ". The 60 mm rod stands at the center of the roof or 51.5 mm toward a corner. "
            "Neither the connector dimensions nor the instrument reference plane are known."
        ),
        both(
            "The same segmented rod and patched box used on page 9. One segment "
            "spanning 7.5 mm carries the source. The ground plane is infinite.",
            "The overview uses the 7.5 mm band on an open tube. A research model "
            "continues the pin through the roof into a 16 mm air line of about 50 Ω. "
            "It models both conductors, refines the tube and caps the tip. Voltage and "
            "current are read at the roof. Both models use Burke’s 780 mm square sheet.",
        ),
        readings(1140)
        + statistics()
        + note(
            "The two sets of errors use the same readings. At 1140 MHz the coax model misses "
            "by 12.51 and 2.12 mS, or 6.49 and 4.82 Ω. The smaller impedance at the center "
            "amplifies the error in admittance. "
            + internal("All sixteen complex admittances", 23)
            + "."
        )
        + "<h3>Tip and feed changes at 1140 MHz on the same outer mesh</h3>"
        + band_check()
        + note(
            "These unranked controls keep the refined mesh outside the opening. "
            "At the center, closing the tip lowers susceptance from 12.26 to 11.06 mS. "
            "Inserting the line raises it to 12.18 mS. The measured value is zero."
        )
        + "<h3>Apparatus and graph uncertainty</h3>"
        + para(
            "Murray reported a 1050 mm sheet. At 1100 MHz two readings of the same "
            "published center curve differ by 7 mS in susceptance. These discrepancies "
            "limit what the residual can tell us about the original connector."
        ),
        anchor("Bhattacharya et al. (1987)", box_url)
        + " &nbsp;·&nbsp; "
        + anchor("Molina, table 1", molina)
        + " &nbsp;·&nbsp; "
        + anchor("Murray, section 5.4.3", murray),
        "box-coax",
    )
