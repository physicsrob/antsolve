"""Two questions about the same twelve rods as the fixed-frequency comparison."""

from .data import mann_url, resonances, rod_values, specimens, tuning_errors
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
            + " supplies the measured frequency. We score all finer meshes, including those that failed checks."
        ),
        anchor("Mann, University of York (1993), table 2.3", mann_url),
        "resonance",
    )
