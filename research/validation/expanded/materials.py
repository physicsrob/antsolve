"""Material effects at measured coordinates, with unsupported objects distinguished."""

from itertools import pairwise

from ..loop.read import coordinate, landmark, read
from ..paired.native import rows
from ..paired.report import require, table, value
from .engines import C, HERE, LAB, WIRES
from .results import compare
from .rods import OSU

OMITTED = "control: metal only, jacket omitted"
LD7 = "wire with LD 7"
CURVE = "NEC-4.2 IS (Stearns graph)"
ROD = "Popovic et al."
DIPOLE = "Peters and Richmond"
BLOCK = "Tulyathan"
LOOP = "Ohio State via Stearns"


def rod_samples(case, level="2"):
    which = "x" if case == "dipole" else "MHz"
    paths = ("native",) if case == "dipole" else ("native", "default")
    data = {}
    for file in paths:
        for r in rows(HERE / f"rods-{file}.csv"):
            if r["case"] == case and r["level"] == level and r["role"] == "sample":
                key = (r["solver"], float(r[which]))
                require(key not in data, key)
                data[key] = value(r, "real", "imag")
    return data


def rod_zeros(case, level="2"):
    data = table(
        HERE / "rods-native.csv", "solver", case=case, level=level, role="zero"
    )
    if case != "dipole":
        data.update(
            table(
                HERE / "rods-default.csv", "solver", case=case, level=level, role="zero"
            )
        )
    require(all(abs(float(r["imag"])) < 0.02 for r in data.values()), case)
    return {k: float(r["MHz"]) for (k,), r in data.items()}


def component(z, q):
    return {"G": z.real, "B": z.imag}[q]


def dipole(level="2"):
    raw = rod_samples("dipole", level)
    dots = rows(LAB / "eight/ordinates.csv")
    model = dict(metal=OMITTED, onec=LD7, default_model="axial jacket")
    for r in dots:
        x = float(r["x"])
        q = r["component"]
        yield compare(
            DIPOLE,
            "length/wavelength " + r["x"],
            q,
            "mS",
            float(r["read_mS"]),
            *(component(raw[s, x], q) for s in WIRES),
            float(r["direct_mS"]),
            **model,
        )
    (obs,) = (
        float(r["x"])
        for r in dots
        if r["component"] == "B" and 0 <= float(r["read_mS"]) < 0.1
    )
    zero = rod_zeros("dipole", level)
    new = table(LAB / "delta/crossings.csv", "case")["inch",]
    trace = table(
        LAB / "independent/landmarks.csv", "figure", source="trace", feature="zero"
    )
    scale = C / OSU
    yield compare(
        DIPOLE,
        "8 in coated dipole",
        "Falling B zero (near-zero dot)",
        "MHz",
        scale * obs,
        *(zero[s] for s in WIRES),
        scale * float(new["x_zero"]),
        published=scale * float(trace["5",]["x"]),
        method=CURVE,
        **model,
    )


def descending(points):
    for (a, x), (b, y) in pairwise(sorted(points)):
        if x >= 0 > y:
            return a + (b - a) * x / (x - y)
    raise ValueError("no sampled descending zero")


def belgrade(level="2"):
    raw = rows(LAB / "belgrade/readings.csv")
    crossings = {}
    for case in ("bare", "coated"):
        model = (
            dict(metal=OMITTED, onec=LD7, default_model="axial partial jacket")
            if case == "coated"
            else dict(default_model="axial tube")
        )
        values = rod_samples(case, level)
        curves = [[] for _ in range(5)]
        for r in raw:
            if r["condition"] != case or r["quality"] != "clear":
                continue
            f = float(r["f_MHz"])
            q = r["component"]
            sample = [
                float(r["Y_mS"]),
                *(component(values[s, f], q) for s in (*WIRES, "default")),
            ]
            yield compare(ROD, f"{case}, {f:g} MHz", q, "mS", *sample, **model)
            if q == "B":
                for c, v in zip(curves, sample, strict=True):
                    c.append((f, v))
        crossings[case] = list(map(descending, curves))
        yield compare(
            ROD, case, "Falling B zero (sampled)", "MHz", *crossings[case], **model
        )
    # Even the omitted-jacket controls move slightly under this sampling
    # operation. The physical shift on a common frequency grid is zero.
    drop = [x - y for x, y in zip(crossings["bare"], crossings["coated"], strict=True)]
    yield compare(
        ROD,
        "bare to coated",
        "Drop in B zero (sampled)",
        "MHz",
        *drop,
        metal=OMITTED,
        onec=LD7,
        default_model="axial partial jacket",
    )


def jacket_loop():
    readings = rows(LAB / "independent/landmarks.csv")
    data = table(HERE / "loops.csv", "solver", "quantity", "x", inches="8", cuts="24")
    model = dict(metal=OMITTED, onec=LD7, default_model="unsupported closed jacketed tube")
    for r in readings:
        if r["figure"] not in ("6", "7") or r["source"] != "OSU":
            continue
        q, x = r["component"], str(float(r["x"]))
        yield compare(
            LOOP,
            f"jacket, perimeter/wavelength {x}",
            q,
            "mS",
            float(r["read_mS"]),
            *(float(data[s, q, x][q + "_mS"]) for s in WIRES),
            None,
            **model,
        )
    (near,) = (
        r
        for r in readings
        if r["figure"] == "7" and r["source"] == "OSU" and r["feature"] == "near_zero"
    )
    (predicted,) = (
        r
        for r in readings
        if r["figure"] == "7" and r["source"] == "trace" and r["feature"] == "zero"
    )
    roots = table(HERE / "loops.csv", "solver", inches="8", cuts="24", quantity="zero")
    yield compare(
        LOOP,
        "8 in jacketed loop",
        "Falling B zero (near-zero dot)",
        "perimeter/wavelength",
        float(near["x"]),
        *(float(roots[s,]["x"]) for s in WIRES),
        None,
        **model,
        method=CURVE,
        published=float(predicted["x"]),
    )


def block_curves():
    """Read the solid (computed) strokes on the original Tulyathan scan."""
    markers = rows(HERE.parent / "loop/markers.csv")
    # x,y of the center of the continuous B trace on the calibrated zero line.
    # In Fig. 3-4b a dot overlaps it. Follow the stroke 25 pixels either side.
    points = {"empty": (1586, 1444), "ptfe": (1400, 1660), "high": (1461, 1480)}
    for load, (u, v) in points.items():
        row = next(r for r in markers if r["load"] == load and r["plot"] == "B")
        x, y = coordinate({**row, "x_marker": u, "y_marker": v})
        require(abs(y) < 0.01, (load, y))
        yield load, x


def blocks():
    p = HERE.parent / "loop"
    samples = table(
        HERE / "loops.csv", "solver", "load", "quantity", "x", inches="12.09", cuts="24"
    )
    methods = dict(
        metal="control: loop only, block omitted", default_model="strip approximation and block"
    )
    for r in rows(p / "samples.csv"):
        load, q, x = r["load"], r["plot"], r["perimeter_over_wavelength"]
        names = methods if load != "empty" else dict(default_model="strip approximation")
        yield compare(
            BLOCK,
            f"{load}, perimeter/wavelength {float(x):.6f}",
            q,
            "mS",
            float(r["read_mS"]),
            *(float(samples[s, load, q, x][q + "_mS"]) for s in WIRES),
            float(r[q + "_mS"]),
            **names,
        )
    obs = read()
    published = dict(block_curves())
    default = {
        (r["load"], r["mesh"]): float(r["perimeter_over_wavelength"])
        for r in rows(p / "solves.csv")
    }
    roots = table(
        HERE / "loops.csv", "solver", inches="12.09", cuts="24", quantity="zero"
    )
    bare = [float(roots[s,]["x"]) for s in WIRES]
    for load in ("empty", "ptfe", "high"):
        names = methods if load != "empty" else dict(default_model="strip approximation")
        x = landmark(obs[load])
        new = default[load, "medium" if load == "empty" else "fine"]
        yield compare(
            BLOCK,
            load,
            "Falling B zero (high uses nearest dot)",
            "perimeter/wavelength",
            x,
            *bare,
            new,
            **names,
            published=published[load],
            method="Tulyathan calculation",
        )
        if load != "empty":
            yield compare(
                BLOCK,
                load,
                "Resonance shift",
                "percent",
                100 * (x / landmark(obs["empty"]) - 1),
                0.0,
                0.0,
                0.0,
                100 * (new / default["empty", "medium"] - 1),
                **names,
                published=100 * (published[load] / published["empty"] - 1),
                method="Tulyathan calculation",
            )
