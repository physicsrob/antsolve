"""Regenerate the guide's wide and narrow plots from the archived samples."""

from argparse import ArgumentParser
from math import cos, isfinite, radians, sin

from ..paired.figures import Figure, GRID, INK, LABEL, OUTPUT, PAPER, RUST, TEAL
from ..paired.native import rows
from ..paired.report import require
from . import beam, metals
from .engines import C, HERE, LAB
from .pipes import DEGREE
from .rods import OSU

INDIGO = "#5b4ca8"
GRAY = "#647c89"


def legend(fig, x, y, label, color=None, dashed=False):
    if color is None:
        fig.dot(x + 8, y, 6.4)
        offset = 24
    else:
        fig.path([(x, y), (x + 36, y)], color, 3.8, dotted=dashed)
        offset = 46
    fig.label(x + offset, y + 6, label, 18, color or INK, "start", True)


def axis(fig, left, top, width, height, title, xticks, yticks, xlabel, extent=None):
    bottom = top + height
    low, high = extent or (xticks[0], xticks[-1])

    def x(v):
        return left + width * (v - low) / (high - low)

    def y(v):
        return bottom - height * (v - yticks[0]) / (yticks[-1] - yticks[0])

    fig.label(left, top - 23, title, 20, INK, "start", True)
    for value in yticks:
        a = y(value)
        fig.path(
            [(left, a), (left + width, a)],
            GRID if value else "#839da6",
            1 if value else 1.7,
        )
        fig.label(left - 12, a + 6, str(value).replace("-", "−"), 17, LABEL, "end")
    for value in xticks:
        a = x(value)
        fig.path([(a, bottom), (a, bottom + 5)], LABEL)
        fig.label(a, bottom + 26, str(value).replace("-", "−"), 17)
    fig.label(left + width / 2, bottom + 55, xlabel, 18)
    return x, y


def coatings(narrow):
    f = Figure(
        (470, 786) if narrow else (920, 419),
        "What the insulation changes on an eight-inch dipole",
        "Ohio State measurements are dots. The jacket brings the falling "
        "zero of susceptance down from about 702 to about 630 MHz. "
        "Both jacket models dip below the measurements above resonance.",
    )
    for index, (label, color, dash) in enumerate(
        (
            ("Measured", None, False),
            ("NEC-2, bare metal", GRAY, True),
            ("OpenNEC, LD 7", INDIGO, False),
            ("Antsolve", TEAL, True),
        )
    ):
        x = (27, 218, 27, 218)[index] if narrow else (68, 240, 510, 743)[index]
        y = 28 + (34 if narrow and index > 1 else 0)
        legend(f, x, y, label, color, dash)
    samples = rows(HERE / "curve.csv")
    require([int(r["MHz"]) for r in samples] == list(range(480, 811, 5)), "plot grid")
    for i, (key, title, ticks) in enumerate(
        (
            ("G", "Conductance, G (mS)", range(0, 21, 5)),
            ("B", "Susceptance, B (mS)", range(-8, 13, 4)),
        )
    ):
        left, top = (62, 129 + 337 * i) if narrow else (62 + 457 * i, 111)
        x, y = axis(
            f,
            left,
            top,
            368,
            235,
            title,
            (500, 575, 650, 725, 800),
            ticks,
            "Frequency (MHz)",
            (480, 810),
        )
        for name, color, dash in (
            ("bare", GRAY, True),
            ("opennec", INDIGO, False),
            ("default", TEAL, True),
        ):
            pts = [(x(float(r["MHz"])), y(float(r[f"{name}_{key}"]))) for r in samples]
            f.path(pts, color, 3.6 if name != "bare" else 2.6, dotted=dash)
        for dot in rows(LAB / "eight/ordinates.csv"):
            mhz = float(dot["x"]) * C / OSU
            if dot["component"] == key and 480 <= mhz <= 810:
                f.dot(x(mhz), y(float(dot["read_mS"])), 5.5, INK, PAPER, 1.5)
    return f.finish()


def crossed(narrow):
    f = Figure(
        (470, 788) if narrow else (920, 422),
        "What a 79.9 mm polyethylene cube scatters at 2 GHz",
        "The dielectric calculation follows the main co-polarized lobe. "
        "The cross-polarized minimum is measured near minus ten degrees "
        "and predicted at zero degrees. Triangles mark the plot floor.",
    )
    dx = 0 if narrow else 207
    legend(f, 38 + dx, 29, "Measured", None)
    legend(f, 190 + dx, 29, "Antsolve dielectric solver", TEAL)
    samples = rows(HERE / "cube.csv")
    for i, (part, title) in enumerate(
        (("6", "Co-polarized, face-on"), ("8", "Cross-polarized, tilted"))
    ):
        left, top = (65, 108 + i * 352) if narrow else (65 + 456 * i, 109)
        x, y = axis(
            f,
            left,
            top,
            359,
            227,
            title + " (dBsm)",
            (-120, -60, 0, 60, 120),
            (-50, -40, -30, -20, -10),
            "Receiver angle (degrees)",
            (-130, 130),
        )
        case = [r for r in samples if r["figure"] == part]

        def point(r, key):
            angle = float(r["receiver_deg"])
            db = float(r[key].removeprefix("<"))
            require(-50 <= db <= -10 and isfinite(db), "RCS display range")
            return x(angle), y(db)

        f.path([point(r, "default_kernel_dBsm") for r in case], TEAL, 3.5)
        for r in case:
            for k, color in (("measured_dBsm", INK), ("default_kernel_dBsm", TEAL)):
                u, v = point(r, k)
                if r[k].startswith("<"):
                    f.path(
                        [(u - 5, v - 3), (u + 5, v - 3), (u, v + 6), (u - 5, v - 3)],
                        color,
                        1,
                        fill=color,
                    )
                elif k == "measured_dBsm":
                    f.dot(u, v, 4.8, INK, PAPER, 1.3)
    return f.finish()


def cylinders(narrow):
    f = Figure(
        (470, 781) if narrow else (920, 408),
        "Thicker cylinders and the importance of the feed",
        "The upper reactance zero moves to shorter heights as the cylinder "
        "widens. NEC-2 follows the first few diameters closely, then loses "
        "the crossing. A different experiment uses a broad metal base above a screen.",
    )
    legend(f, 17, 28, "Measured")
    legend(f, 134, 28, "NEC-2 / OpenNEC", RUST, True)
    legend(f, 345, 28, "Antsolve", TEAL)
    x, y = axis(
        f,
        68,
        107,
        362,
        222,
        "Height at upper reactance zero (m)",
        (0, 25, 50, 75, 100, 125),
        (1.4, 1.6, 1.8, 2.0, 2.2, 2.4),
        "Cylinder diameter (mm)",
        (0, 130),
    )
    data = [r for r in metals.brown() if r["quantity"] == "Upper X zero height"]
    pts = [(1000 * DEGREE * float(r["case"][2:].split()[0]), r) for r in data]
    for _, r in pts:
        require(
            r["nec2"] == r["opennec"] or abs(r["nec2"] - r["opennec"]) < 0.01,
            "separate the two traces",
        )
    for key, color in (("nec2", RUST), ("default", TEAL)):
        f.path(
            [(x(d), y(DEGREE * r[key])) for d, r in pts if r[key] is not None],
            color,
            3.8,
            dotted=key == "nec2",
        )
    for d, r in pts:
        f.dot(x(d), y(DEGREE * r["measured"]), 5.8)
    tx, ty = (4, 387) if narrow else (461, 0)
    f.parts.append(f'<g transform="translate({tx} {ty})">')
    f.label(235, 35, "A second test at 60 MHz", 20, INK, "middle", True)
    f.label(235, 66, "286 mm diameter", 18, INK)
    f.path([(75, 94), (75, 79), (355, 79), (355, 94)], LABEL, 1.5)
    f.parts.append('<rect x="75" y="100" width="280" height="129" fill="#dce8ec"/>')
    f.path([(75, 99), (75, 229), (355, 229), (355, 99)], INK, 4)
    f.path([(75, 219), (355, 219)], INK, 1)
    f.path([(215, 230), (215, 327)], RUST, 7)
    f.path([(26, 286), (201, 286)], INK, 4)
    f.path([(229, 286), (412, 286)], INK, 4)
    for u in (201, 229):
        f.path([(u, 286), (u, 327)], INK, 2)
    f.label(215, 144, "Metal cylinder", 20, INK, "middle", True)
    f.label(215, 174, "with a flat base", 18)
    f.label(242, 262, "14 mm gap", 18, RUST, "start", True)
    f.label(30, 265, "Screen", 18, INK, "start")
    f.label(26, 321, "6.35 mm pin", 18, RUST, "start", True)
    f.path([(146, 315), (178, 315), (209, 275)], RUST, 1.6)
    f.label(232, 368, "Feed detail, gap enlarged", 17, LABEL)
    f.parts.append("</g>")
    return f.finish()


def sphere(narrow):
    fig = Figure(
        (470, 859) if narrow else (920, 462),
        "A dielectric sphere reverses the dipole beam when frequency changes",
        "Polar radius is the fraction of peak power. The sphere is to the right. "
        "At 8.70 GHz the strongest radiation points right and at 9.74 GHz it points left. "
        "Antsolve overpredicts the side lobes at 8.70 GHz. The bare dipole is symmetric.",
    )
    dense = rows(HERE / "sphere-curves.csv")
    observed = list(beam.traces())
    sampled = beam.models()
    legend(fig, 33 if narrow else 112, 29, "Measured")
    legend(fig, 185 if narrow else 296, 29, "NEC-2 / OpenNEC, bare", GRAY, True)
    legend(
        fig, 120 if narrow else 604, 61 if narrow else 29, "Antsolve with sphere", TEAL
    )
    radius = 142
    for i, (f, title) in enumerate(((8700, "8.70 GHz"), (9740, "9.74 GHz"))):
        cx = 235 if narrow else 232 + 456 * i
        cy = 280 + 361 * i if narrow else 246
        fig.label(cx, cy - 172, title, 22, INK, bold=True)
        for scale in (1, 0.5):
            fig.dot(cx, cy, radius * scale, "none", GRID, 1.6)
        for a in range(0, 180, 30):
            u, v = radius * cos(radians(a)), radius * sin(radians(a))
            fig.path([(cx - u, cy - v), (cx + u, cy + v)], GRID, 1)
        fig.label(cx - radius - 36, cy + 6, "180°", 18)
        fig.label(cx + radius + 25, cy + 6, "0°", 18)
        series = [d for d in dense if int(d["MHz"]) == f]
        require(
            [int(r["angle"]) for r in series] == list(range(360)), "one degree grid"
        )
        require(all(r["nec2_bare"] == r["opennec_bare"] for r in series), "bare curves")

        def point(a, r):
            return cx + radius * r * cos(radians(a)), cy - radius * r * sin(radians(a))

        for key, model, color in (
            ("nec2_bare", "nec2", GRAY),
            ("default", "fine", TEAL),
        ):
            require(
                all(
                    abs(float(series[a][key]) - sampled[f, a, model]) < 1e-9
                    for a in range(0, 360, 10)
                ),
                "one-degree curves must match the scored pattern",
            )
            line = [point(a, float(r[key]) ** 2) for a, r in enumerate(series)]
            fig.path([*line, line[0]], color, 3.5, dotted=key == "nec2_bare")
        for frequency, angle, measured, _ in observed:
            if frequency == f:
                fig.dot(*point(angle, measured), 4.6, INK, PAPER, 1.2)
    fig.label(
        235 if narrow else 460,
        813 if narrow else 419,
        "0° points toward the sphere",
        18,
        INK,
        bold=True,
    )
    fig.label(
        235 if narrow else 460,
        838 if narrow else 443,
        "Rings mark 50% and 100% of peak power",
        17,
    )
    return fig.finish()


def render(write=False):
    for stem, draw in (
        ("jacket-comparison", coatings),
        ("cylinder-feed", cylinders),
        ("cube-scattering", crossed),
        ("sphere-beam", sphere),
    ):
        for suffix in ("", "-narrow"):
            path = OUTPUT / f"{stem}{suffix}.svg"
            text = draw(bool(suffix))
            if write:
                path.write_text(text, encoding="utf-8")
            require(path.read_text(encoding="utf-8") == text, f"stale plot {path.name}")


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--write", action="store_true")
    render(p.parse_args().write)
