"""Image impedance, stationary X readings, and the upper zero of a cylindrical radiator."""

from ..paired.native import rows
from ..paired.report import require, table, value
from .engines import HERE, WIRES
from .pipes import observations
from .results import compare

YORK = "Mann"
BROWN = "Brown and Woodward"


def york():
    data = table(HERE / "rods-native.csv", "solver", "x", case="york")
    data.update(table(HERE / "rods-default.csv", "solver", "x", case="york", level="2"))
    for row in rows(HERE.parent / "york/table.csv"):
        h = row["height_mm"]
        series = [data[s, h] for s in (*WIRES, "default")]
        require(all(float(r["MHz"]) == float(row["MHz"]) for r in series), h)
        # The measurement is the resistance at resonance. Residual X in
        # the raw table is diagnostic. Do not invent a second observation.
        yield compare(
            YORK,
            f"{h} mm, {row['MHz']} MHz",
            "Image resistance",
            "ohm",
            float(row["measured_image_R_ohm"]),
            *(float(r["real"]) for r in series),
            metal="image wire",
            default_model="axial image tube",
        )


def pipe_values(level):
    main = table(
        HERE / "pipes-native.csv",
        "solver",
        "diameter",
        "height",
        role="reading",
        level=level,
    )
    main.update(
        table(
            HERE / "pipes-default.csv",
            "solver",
            "diameter",
            "height",
            role="reading",
            level="2",
        )
    )
    roots = table(
        HERE / "pipes-native.csv", "solver", "diameter", role="crossing", level=level
    )
    roots.update(
        table(
            HERE / "pipes-default.csv", "solver", "diameter", role="crossing", level="1"
        )
    )
    for r in roots.values():
        require(abs(float(r["X"])) < 0.1 and float(r["R"]) > 0, r)
    return main, roots


def brown(level="1"):
    main, roots = pipe_values(level)
    around = {"1": "12", "2": "16"}[level]
    patch = [
        table(HERE / file, "height", around=around)
        for file in ("cylinder.csv", "onec-cylinder.csv")
    ]
    for d, h, obs in observations():
        samples = [value(main[s, str(d), str(h)], "R", "X") for s in (*WIRES, "default")]
        case = f"D={d:g} deg, A={h:g} deg"
        if obs is not None:
            yield compare(
                BROWN,
                case,
                "Impedance",
                "ohm",
                obs,
                *samples,
                metal="stepped wire (unstable)",
                default_model="axial gap",
            )
            dx, onec = (value(data[str(h),], "R", "X") for data in patch)
            yield compare(
                BROWN,
                case,
                "Impedance with surface control",
                "ohm",
                obs,
                dx,
                None,
                onec,
                samples[-1],
                metal="closed patches and pin (unstable)",
                default_model="axial gap",
            )
        else:
            yield compare(
                BROWN,
                case,
                "Reactance at measured upper zero",
                "ohm",
                0.0,
                *(z.imag for z in samples),
                metal="stepped wire",
                default_model="axial gap",
            )
            points = [roots.get((s, str(d))) for s in (*WIRES, "default")]
            yield compare(
                BROWN,
                f"D={d:g} deg",
                "Upper X zero height",
                "deg",
                h,
                *(float(p["height"]) if p else None for p in points),
                metal="stepped wire",
                default_model="axial gap",
            )
