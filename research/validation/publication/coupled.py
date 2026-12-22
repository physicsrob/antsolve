"""The two measured current components and an unranked observation check."""

from ..ladder import response
from . import graphics as g
from .data import current_errors, current_rows, morita_url
from .layout import (
    anchor,
    article,
    both,
    exp,
    info,
    internal,
    keys,
    note,
    para,
    raw,
    render,
    score,
    scores,
    series,
    sub,
    table,
)

names = {"open250": "Open, 250 mm", "open500": "Open, 500 mm", "folded250": "Folded, 250 mm"}
reference = anchor("Morita &amp; Faflick (1951)", morita_url) + " &nbsp;·&nbsp; Figs. 3, 5 and 8"
instrument = "https://www.worldradiohistory.com/Archive-IRE/50s/IRE-1950-08.pdf#page=84"


def schematic():
    """The feed, top connection and sign convention are shared by all the tables."""
    parts = []
    for x, label, closed in ((45, "Open tips", False), (340, "Folded pair", True)):
        a, b = x + 52, x + 165
        parts += [
            g.line(x, 123, x + 222, 123, g.slate, 4),
            g.txt(x + 110, 27, label, 19, g.ink, w=700),
            g.line(a, 46, a, 96, g.ink, 6),
            g.line(b, 46, b, 122, g.ink, 6),
            g.dot(a, 109, 11, g.orange),
            g.txt(a + 20, 115, "1 V", 18, g.orange, "start", 700),
        ]
        if closed:
            parts.append(g.line(a - 3, 46, b + 3, 46, g.ink, 6))
        for rod, subscript in ((a, "1"), (b, "2")):
            dx = rod + 18
            parts += [
                g.line(dx, 88, dx, 56, g.teal, 3),
                g.path([(dx - 6, 64), (dx, 56), (dx + 6, 64)], g.teal, 3),
                g.txt(dx + 12, 79, "I" + subscript, 18, g.teal, "start", 700),
            ]
    parts += [
        g.line(595, 20, 595, 120, g.light, 2),
        g.txt(626, 38, "Both currents positive up", 19, g.ink, "start", 700),
        g.txt(626, 74, "Common     | I1 + I2 | / 2", 20, g.teal, "start", 600),
        g.txt(626, 108, "Differential  | I1 − I2 | / 2", 20, g.teal, "start", 600),
    ]
    return g.svg(
        142,
        "".join(parts),
        "Left rod driven, right rod grounded. The folded pair also joins the tips. "
        "Use upward complex currents for the half-sum and half-difference.",
        "",
    )


def row(r, label):
    return series(label, [float(r[k]) for k in ["measured"] + keys])


def stations(mode):
    return raw(
        ["Pair", "Height, mm"],
        [row(r, [names[r["case"]], render(float(r["z_mm"]), 1)]) for r in current_rows(mode)],
        "dense stations",
    )


def errors():
    return scores(
        "Mean absolute error, mA/V",
        [
            score("Common per rod", current_errors("common")),
            score("Differential", current_errors("differential")),
        ],
        "dense",
    )


def common():
    return exp(
        20,
        "Feeder currents",
        "Common current on two parallel rods",
        para(
            "At 300 MHz Morita and Faflick measured current magnitude and phase on rods "
            "6.35 mm in diameter, 40 mm apart. They moved a loop along a slot, then swapped the "
            "feed and short to read the other rod. We combined the two complex readings "
            "at five heights per pair before taking magnitudes."
        )
        + schematic(),
        both(
            "Thin wires above a perfect plane by reflection. A 20 mm source in the full "
            "image gives 1 V above the plane. We interpolate between segment centers.",
            "Smooth tubes with the same drive. We integrate current around each rod. "
            "The folded pair has rounded corners of radius 6.35 mm.",
        ),
        sub("Common current per rod, mA/V")
        + stations("common")
        + note(
            "All three models fall below all 15 readings. Their mean errors differ by only "
            "0.02 mA/V. Moving the graph readings by three pixels can change the inferred "
            "short-pair current by up to 1.79 mA/V. "
            + internal("Page 21 gives the differential current and probe check.", 21)
        ),
        reference + " &nbsp;·&nbsp; pp. 1561–1565",
    )


def pickup():
    with response.SAVED.open() as stream:
        trials = response.read_trials(stream)
    measured = [current_rows(mode)[0] for mode in ("common", "differential")]
    rows = [info("Published traces", *(render(float(r["measured"])) for r in measured))]
    for key, name in (
        (None, "Metal current around the rod"),
        ("toward", "Loop facing the other rod"),
        ("side", "Loop facing sideways"),
        ("away", "Loop facing away"),
    ):
        signals = response.response(trials, "open250", "refined", 0.25, key)
        rows.append(info(name, *(render(abs(signal)) for signal in signals)))
    return table(["Observation at 39.8 mm", "Common", "Differential"], rows, "dense")


def differential():
    return article(
        21,
        "Experiment 19 &nbsp; / &nbsp; Feeder currents",
        "Differential current and probe response",
        para(
            "The same "
            + internal("three pairs of rods", 20)
            + " give the differential current. Take half the difference between "
            "the complex currents, both referenced upward. Heights are above the screen."
        )
        + sub("Differential current, mA/V")
        + stations("differential")
        + errors()
        + note(
            "For the short open pair the measured input impedance magnitude was 21.8 Ω. Antsolve "
            "gives 17.08 Ω, so it draws more current per volt. At 39.8 mm, dividing by the "
            "respective input currents gives 0.915 measured and 0.952 in Antsolve."
        )
        + "<h2>Pickup orientation on the short open pair</h2>"
        + para(
            "A 2 × 5 mm loop samples the magnetic field on one side of the rod. "
            "We used the finer Antsolve solution and changed only the loop bearing. "
            "Each pair of signals uses the same calibration to the calculated feed current."
        )
        + pickup()
        + note(
            "Values in mA/V. The original bearing is unknown. These three orientations "
            "test sensitivity and receive no rank. The differential current stays high in all three."
        ),
        reference + " &nbsp;·&nbsp; " + anchor("Morita (1950), probe", instrument),
        "reference",
    )


def samples():
    """Show the same two components at the first cut on each pair."""
    rows = []
    for i in (0, 5, 10):
        for mode in ("common", "differential"):
            r = current_rows(mode)[i]
            rows.append(row(r, [names[r["case"]], render(float(r["z_mm"]), 1), mode.capitalize()]))
    return raw(["Pair", "mm", "Mode, mA/V"], rows, "dense") + errors()
