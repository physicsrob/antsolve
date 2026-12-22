"""Compare the two finite wire grids, the image dipoles and the conducting sheet."""

from argparse import ArgumentParser
import math
from statistics import mean

from ..paired.native import emit
from .check import ARCHIVE, impedance, read, rows
from .wire import ENGINES, HERE, geometry

NAMES = (*ENGINES, "default")


def wire_screens(observations, inputs):
    indexed = {}
    meshes = {}
    for r in inputs:
        height = int(r["height_mm"])
        level = int(r["level"])
        name = r["solver"]
        key = height, level, name
        if (
            key in indexed
            or height not in observations
            or level not in (1, 2)
            or name not in ENGINES
        ):
            raise ValueError(f"unexpected grid {key}")
        f = float(observations[height]["MHz"])
        if (height, level) not in meshes:
            meshes[height, level] = geometry(height, f, level)[1:]
        steps, depth, span, count = meshes[height, level]
        if (int(r["steps"]), int(r["depth"]), int(r["segments"])) != (steps, depth, count):
            raise ValueError(f"wrong screen for {key}")
        if float(r["MHz"]) != f or abs(float(r["span_mm"]) - span) > 1e-12:
            raise ValueError(f"changed frequency or drive for {key}")
        if not all(math.isfinite(float(x)) for k, x in r.items() if k != "solver"):
            raise ValueError(f"nonfinite result for {key}")
        if min(impedance(r).real, float(r["power_ratio"]), float(r["coarse_power_ratio"])) <= 0:
            raise ValueError(f"nonpositive result for {key}")
        indexed[key] = r
    if len(indexed) != 4 * len(observations):
        raise ValueError("expected two screens per wire program and height")
    return indexed


def defect(record):
    """The surface calculation retains the maximum over three drive widths."""
    if "balance" in record:
        return float(record["balance"])
    return abs(float(record["power_ratio"]) - 1)


def dataset():
    lab, metal = read(ARCHIVE)
    wire = wire_screens(lab, rows(HERE / "wire.csv"))
    original = {}
    for name, level in (("native", 1), ("default", 2)):
        for r in rows(HERE.parent / f"expanded/rods-{name}.csv"):
            if r["case"] == "york" and r["solver"] in NAMES and int(r["level"]) == level:
                h = int(r["x"])
                if float(r["MHz"]) != float(lab[h]["MHz"]) or (h, r["solver"]) in original:
                    raise ValueError("misaligned image dipoles")
                original[h, r["solver"]] = complex(float(r["real"]), float(r["imag"]))
    for h, r in sorted(lab.items()):
        if not math.isclose(
            float(metal["square", h]["span_mm"]), float(wire[h, 2, "nec2"]["span_mm"])
        ):
            raise ValueError("the three models should have the same base interval")
        for name in NAMES:
            old = original[h, name]
            surface = name == "default"
            primary = metal["square", h] if surface else wire[h, 2, name]
            grid = impedance(primary)
            coarse = metal["coarse", h] if surface else wire[h, 1, name]

            yield dict(
                height_mm=h,
                MHz=r["MHz"],
                solver=name,
                span_mm=primary["span_mm"],
                measured_image_R_ohm=r["measured_image_R_ohm"],
                infinite_R_ohm=old.real,
                infinite_X_ohm=old.imag,
                square_R_ohm=grid.real,
                square_X_ohm=grid.imag,
                grid_segments=primary.get("segments", ""),
                surface_unknowns=primary.get("unknowns", ""),
                square_power_ratio=primary.get("power_ratio", ""),
                square_abs_defect=defect(primary),
                coarse_grid_segments=coarse.get("segments", ""),
                coarse_surface_unknowns=coarse.get("unknowns", ""),
                coarse_R_ohm=coarse["image_R_ohm"],
                coarse_X_ohm=coarse["image_X_ohm"],
                coarse_power_ratio=coarse.get("power_ratio", ""),
                coarse_abs_defect=defect(coarse),
            )


def report(records):
    for name in NAMES:
        data = [r for r in records if r["solver"] == name]
        for model in ("infinite", "square", "coarse"):

            def err(r):
                return abs(float(r[model + "_R_ohm"]) - float(r["measured_image_R_ohm"]))

            print(
                name,
                model,
                "mean R error (ohm) for first six / last four / all, then mean |X|",
                *(round(mean(map(err, group)), 5) for group in (data[:6], data[-4:], data)),
                round(mean(abs(float(r[model + "_X_ohm"])) for r in data), 5),
            )
        for model in ("coarse", "square"):
            if name not in ENGINES:
                print(model, "Max power discrepancy", max(r[model + "_abs_defect"] for r in data))
                continue
            powers = [float(r[model + "_power_ratio"]) for r in data]
            print(
                name,
                model,
                "power range",
                min(powers),
                max(powers),
                "outside 1%",
                sum(abs(x - 1) > 0.01 for x in powers),
            )
        shifts = {
            r["height_mm"]: abs(impedance(r, "square") - impedance(r, "coarse")) for r in data
        }
        print(name, "changes over one ohm", {h: round(d, 3) for h, d in shifts.items() if d > 1})
    print(
        "Largest change in power ratio with twice the angular steps",
        max(
            abs(float(r["power_ratio"]) - float(r["coarse_power_ratio"]))
            for r in rows(HERE / "wire.csv")
        ),
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--csv", action="store_true")
    if p.parse_args().csv:
        emit(dataset())
    else:
        report(list(dataset()))
