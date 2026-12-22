"""Two questions about the same twelve rods as the fixed-frequency comparison."""

from .data import cut_lengths, mann_url, read, resonances, rod_values, specimens, tuning_errors
from .layout import (
    anchor,
    both,
    exp,
    headers,
    info,
    internal,
    keys,
    note,
    para,
    render,
    score,
    scores,
    series,
    sub,
    table,
)

feed_variants = [
    r for name in ("york", "pins", "refined") for r in read(f"../feedstudy/{name}.csv")
]


def values(row, results, key, reference):
    return [float(row[reference]), *rod_values(results, row, key)]


def frequency_row(row):
    return series(row["height_mm"], values(row, resonances, "predicted_MHz", "MHz"))


def flags(results, field):
    return [
        f"{sum(int(results[row['height_mm'], k][field]) for row in specimens)} / {len(specimens)}"
        for k in keys
    ]


def worst(results, field, factor=1):
    values = (
        factor * max(abs(float(results[row["height_mm"], k][field])) for row in specimens)
        for k in keys
    )
    return ["&lt;0.01" if 0 < v < 0.005 else render(v) for v in values]


def frequencies():
    rows = [
        frequency_row(row)
        + series([], values(row, resonances, "image_R_ohm", "measured_image_R_ohm"))
        for row in specimens
    ]
    matrix = table(["mm"] + (["Meas."] + headers) * 2, rows, "resonances")
    matrix = matrix.replace(
        "<thead>",
        '<thead><tr><th>Height</th><th colspan="4">Resonant frequency, MHz</th>'
        '<th colspan="4">Resistance at resonance, Ω</th></tr>',
    )
    return exp(
        25,
        "Experiment 12 &nbsp; / &nbsp; Frequency from dimensions",
        "Resonance of a rod on a square screen",
        para(
            "Mann tested twelve 6.35 mm diameter rods on a 1.22 m square sheet. "
            "He reported twice the monopole resistance where reactance crossed zero."
        ),
        both(
            "A wire rod meets a grid. All solvers find the rising zero of reactance from dimensions alone.",
            "A tube joins a sheet. The drive spans the same length as on the wire. All models omit the BNC connector.",
        ),
        matrix
        + sub("Mean absolute errors and numerical checks · all twelve rods")
        + scores(
            "Quantity",
            [
                score("Resonant frequency, %", tuning_errors(resonances, "error_pct")),
                score("Resistance at own resonance, Ω", tuning_errors(resonances, "image_R_ohm")),
                info("Mesh shift over 0.25%", *flags(resonances, "mesh_flag")),
                info("Largest mesh shift, %", *worst(resonances, "mesh_change_pct")),
                info("Power discrepancy over 1%", *flags(resonances, "power_flag")),
                info("Largest power discrepancy, %", *worst(resonances, "power_defect", 100)),
            ],
            "dense tuning-errors",
        )
        + note(
            "Each solver gives resistance at its own frequency. "
            + internal("Page 13", 13)
            + " supplies the measured frequency. We score all finer meshes, including those that failed checks. "
            + internal("Rod lengths at a target frequency", 26)
            + "."
        ),
        anchor("Mann, University of York (1993), table 2.3", mann_url),
        "resonance",
    )


def cut_row(row):
    cells = series(row["MHz"], values(row, cut_lengths, "cut_mm", "height_mm"))
    # Retain the published whole millimetres on a specimen cut to ±1 mm.
    cells[1] = (row["height_mm"], "meas")
    return cells


def cut_table(indices):
    return table(
        ["Target, MHz", "Nominal, mm", *(name + ", mm" for name in headers)],
        [cut_row(specimens[i]) for i in indices],
        "dense rod-cuts",
    )


def pin_table():
    rod = cut_lengths["74", "default"]
    pins = {r["case"]: r for r in feed_variants if r["height_mm"] == "74"}
    rows = []
    for component in ("R", "X"):
        field = component + "_ohm"
        rows.append(
            info(
                component,
                specimens[0]["measured_image_R_ohm"] if component == "R" else "0.00",
                render(rod["image_" + field]),
                *(render(pins[key][field]) for key in ("coax", "pin1", "pin2")),
            )
        )
    return table(
        [
            "Ω",
            "Measured",
            render(rod["cut_mm"]) + " mm rod",
            "Flush feed",
            "3.175 mm pin",
            "6.350 mm pin",
        ],
        rows,
        "dense pin-test",
    )


def lengths():
    return exp(
        26,
        "Experiment 12 &nbsp; / &nbsp; Length from frequency",
        "Rod cuts for a target resonance",
        para(
            "Mann measured the "
            + internal("same twelve rods", 25)
            + " on a 1.22 m square screen. We use each measured resonance as a design target and compare the proposed length with the original nominal cut."
        ),
        both(
            "Vary the rod length above the driven segment. Keep the grid and drive fixed.",
            "Stretch the middle of the tube. Each solver verifies zero reactance at its cut.",
        ),
        cut_table(range(len(specimens)))
        + scores(
            "All twelve rods",
            [
                score("Mean absolute cut error, mm", tuning_errors(cut_lengths, "error_mm")),
                info("Mesh shift over 1 mm", *flags(cut_lengths, "mesh_flag")),
                info("Power discrepancy over 1%", *flags(cut_lengths, "power_flag")),
            ],
            "dense cut-errors",
        )
        + note(
            "Within the reported ±1 mm tolerance, Antsolve’s mean absolute error could be 0.27 mm below "
            "or 0.33 mm above either wire grid’s. The nominal ranking can reverse."
        )
        + sub("Feed sensitivity at 886.73 MHz · Antsolve, twice the monopole impedance")
        + pin_table()
        + note(
            "The longer rod uses a voltage band. The last three models keep the tip at 74 mm and use a "
            "flush 3.175 mm radius pin or two exposed lengths of a 0.794 mm radius pin. Actual pin dimensions are unknown."
        ),
        anchor("Mann, University of York (1993), table 2.3 and cutting tolerance", mann_url),
        "resonance",
    )
