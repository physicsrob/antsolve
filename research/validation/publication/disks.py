"""Rod and circular screen measurements from one laboratory campaign."""

from ..monopole.grid import network
from ..monopole.open_grids import matched
from . import graphics as g
from .data import disk_magnitude_errors, disk_rods, disk_trials, disk_z_errors
from .layout import anchor, both, exp, internal, keys, note, para, raw, render, series, sub, table

paper = "https://doi.org/10.1029/2024RS008068"
osf = "https://doi.org/10.17605/OSF.IO/PKE4B"
source = (
    anchor("Hynes and Vaughan (2024), Table 2 and Fig. 8", paper)
    + " &nbsp;·&nbsp; "
    + anchor("Analyzer data and offsets", osf)
)


def screens():
    # Section through the centre, then a plan view of the actual 319-segment deck.
    s = (
        g.txt(24, 31, "Side view", 19, g.ink, "start", 700)
        + g.line(215, 16, 215, 130, g.teal, 8)
        + g.line(58, 130, 207, 130, g.ink, 6)
        + g.line(223, 130, 372, 130, g.ink, 6)
        + g.line(206, 130, 206, 182, g.ink, 4)
        + g.line(224, 130, 224, 182, g.ink, 4)
        + g.line(215, 130, 215, 182, g.teal, 5)
        + g.txt(234, 64, "125 mm rod", 19, g.teal, "start", 700)
        + g.txt(60, 115, "Copper disk", 18, g.ink, "start")
        + g.txt(240, 169, "Coaxial feed", 18, g.ink, "start")
        + g.line(412, 19, 412, 180)
        + g.txt(651, 51, "Wire grid from above", 19, g.ink, "start", 700)
        + g.txt(651, 80, "100 mm disk radius", 18, g.slate, "start")
        + g.txt(651, 108, "304 grid segments", 18, g.slate, "start")
        + g.txt(651, 136, "15 rod segments", 18, g.slate, "start")
        + g.txt(651, 164, "Rod at the center", 18, g.teal, "start")
        + '<circle cx="534" cy="100" r="84" fill="none" stroke="#ad4a1e" stroke-width="2.3"/>'
    )
    edges, _ = network(6, 2)
    assert len(edges) == 304
    for (x, y), (u, v) in edges:
        s += g.line(534 + 3.5 * x, 100 + 3.5 * y, 534 + 3.5 * u, 100 + 3.5 * v, g.ink, 1.25)
    return g.svg(
        200,
        s + g.dot(534, 100, 5, g.teal),
        "The central rod meets the disk at a coaxial opening. The square wire grid has smaller cells near the rod and a stepped rim around the circular outline.",
        "",
        "disk-view",
    )


def rod_table(cls="tight"):
    return raw(
        "Disk radius, mm", [series(str(r), values) for r, values in disk_rods], cls + " rod-table"
    )


def common_grid():
    rows = []
    for n, group in matched():
        values = [disk_rods[0][1][0]] + [z for z, _ in group]
        rows.append(series([str(n), "Z, Ω"], values))
        rows.append(series([str(n), "Power, %"], [100] + [p * 100 for _, p in group], 3))
    return table(
        ["Segments", "Test", "Reference", "NEC-2", "OpenNEC", "Antsolve wire"], rows, "dense"
    )


def impedance():
    return exp(
        18,
        "Finite screens",
        "125 mm monopole on four copper disks",
        para(
            "Hynes and Vaughan measured a 0.5 mm radius rod at 599.6 MHz in an anechoic chamber. A coaxial cable fed it through a 0.8 mm copper disk. We used a positive phase correction for the reported cable offsets."
        )
        + screens(),
        both(
            "A 15-segment rod with a base drive. A connected square wire grid approximates the disk. The grid follows the circular edge in steps.",
            "A round rod and a thin metal disk with a flush coaxial feed. We assumed pin and shield radii of 0.625 and 2.095 mm and a lossless fill with εᵣ = 2.1.",
        ),
        sub("Input impedance at the feed, Ω")
        + rod_table()
        + note(
            "Mean errors were "
            + render(disk_z_errors[0])
            + " Ω for NEC-2, "
            + render(disk_z_errors[1])
            + " Ω for OpenNEC and <b>"
            + render(disk_z_errors[2])
            + " Ω</b> for Antsolve. We knew these four measurements before calculating the other 14 on "
            + internal("page 19", 19)
            + "."
        )
        + sub("Same wire grid in all three solvers, 100 mm disk radius")
        + common_grid()
        + note(
            "Reference values are measured impedance and the 100% ratio of radiated to accepted power for lossless wires. Antsolve warns about close conductors. Its finer grid balances power but gives 4.01 Ω excess reactance. The disk model also changes the feed."
        ),
        source,
    )


def reflection_table(cls="dense"):
    rows = []
    for v in disk_trials:
        a = v["default", "nominal"]
        dims = [str(a[k]) for k in ("MHz", "wire_radius_mm", "length_mm", "disk_radius_mm")]
        values = [a["measured_abs_S11"]] + [v[key, "nominal"]["predicted_abs_S11"] for key in keys]
        rows.append(series(dims, values, 4))
    return raw(["MHz", "Rod radius", "Length", "Disk radius"], rows, cls + " disk-trials")


def reflection():
    return exp(
        19,
        "Finite screens",
        "Monopoles of varying length and radius",
        para(
            "In the same chamber study, Hynes and Vaughan varied the rod and the copper disk. We saved all predictions for these 14 configurations before reading their analyzer traces. The paper and the four 125 mm results were already known."
        ),
        both(
            "A base drive on a 15-segment rod and a finite wire grid. We specified two grids per disk in advance and used the finer one throughout.",
            "A circular conducting disk with the coaxial feed on "
            + internal("page 18", 18)
            + ". The calculation uses the stated dimensions without adjusting the rod length or feed to the data.",
        ),
        sub("Magnitude of 50 Ω reflection at the published frequency")
        + note(
            "All dimensions are in mm. We interpolated complex reflection before taking its magnitude. A matched lossless cable changes phase while preserving this quantity."
        )
        + reflection_table("xdense")
        + sub("Mean absolute error across 14 configurations")
        + note(
            "NEC-2 and OpenNEC each averaged "
            + render(disk_magnitude_errors[0], 4)
            + " and Antsolve averaged <b>"
            + render(disk_magnitude_errors[2], 4)
            + "</b>. On the three thinnest rods the errors were closer, 0.0222 versus 0.0212. Antsolve’s largest error was 0.0404 on the 57.5 mm rod."
        )
        + note(
            "<strong>Power check.</strong> The lossless wire grids in the table radiate only 79–93% of input power. Both wire programs miss the 1% tolerance on both grids in every case. Antsolve’s disk calculation balances power within 0.001%. Refinement changes its predicted magnitude by less than 0.000007."
        ),
        source,
    )
