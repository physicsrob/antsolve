"""Replay the measurements against fixed-current reference integrations."""

from argparse import ArgumentParser
from math import hypot, isclose, sqrt
from pathlib import Path

from experiments.assembly.route.local.assess import read
from experiments.assembly.route.local.rule import GRIDS
from experiments.field.local import assess as reference
from experiments.field.local.assess import number, phasor

HERE = Path(__file__).resolve().parent
DATA = reference.HERE / "evidence"
LEVELS = {"mean": 1, "wire_angular": 2, **GRIDS}


def check_result(r):
    for field in r:
        if field.endswith("_v_m") and number(r, field) < 0:
            raise ValueError(f"negative RMS or change in {field}")
    total = number(r, "total_v_m")
    components = hypot(number(r, "axial_v_m"), number(r, "hoop_v_m"))
    if not isclose(total, components, rel_tol=1e-12):
        raise ValueError("inconsistent tangential RMS")
    raw = hypot(number(r, "raw_axial_v_m"), number(r, "raw_hoop_v_m"))
    if abs(total - raw) > number(r, "seam_v_m") + 1e-12 * max(total, raw):
        raise ValueError("seam correction violates the triangle inequality")
    if number(r, "omitted_v_m") > total * (1 + 1e-12):
        raise ValueError("omitted RMS exceeds total")


def integrated(label, side, start):
    """Combine the two phase-shifted six-angle integrals in mean square."""
    if start == 1.70:
        rows = read(DATA / f"end-{label}.csv")
        return [r for r in rows if r["method"] == "lower_end"]
    groups = reference.read_case(DATA, label)[side, start]
    if label not in GRIDS:
        return groups["angular_control"]
    rows = groups["subtract"]
    for r, other in zip(rows, groups["shifted"], strict=True):
        for field in ("axial2", "hoop2"):
            r[field] = (number(r, field) + number(other, field)) / 2
    return rows


def sparse(label, side, start, rings):
    """Same Gauss nodes evaluated at the surface limit by the modal code."""
    data = read(DATA / f"sample-{label}.csv")
    rows = [
        r
        for r in data
        if r["leg"] == side and number(r, "start_m") == start and int(r["rings"]) == rings
    ]
    if len(rows) != LEVELS[label]:
        raise ValueError("incomplete reference sample")

    def rms(*fields):
        return sqrt(sum(number(r, key) for r in rows for key in fields) / len(rows))

    return {
        "omitted_v_m": rms("missing_axial2", "missing_hoop2"),
        "raw_axial_v_m": rms("axial2"),
        "raw_hoop_v_m": rms("hoop2"),
    }


def expected(label):
    spans = {("plus", 8.0, 2)}
    if label in GRIDS:
        spans.update({("plus", 1.70, 2), ("plus", 13.04, 2)})
    if label == "wire_finer":
        spans.remove(("plus", 8.0, 2))
        spans.add(("minus", 8.0, 2))
    if label == "wire_axial":
        spans.add(("plus", 1.70, 4))
    return spans


def assess(folder):
    print("Dipole panel in radii, Gauss rings, direct RMS (V/m), percent difference")
    controls = {(w, n) for w in (2.5, 10, 50, 250, 1260) for n in (2, 4)}
    for r in read(folder / "dipole.csv"):
        check_result(r)
        width = number(r, "width")
        n = int(r["rings"])
        controls.remove((width, n))
        direct = number(r, "direct76_v_m")
        if abs(number(r, "direct48_v_m") / direct - 1) > 1e-6:
            raise ValueError("check the direct integral")
        change = 100 * (number(r, "total_v_m") / direct - 1)
        print(width, 2 * n, f"{direct:.6g}", f"{change:+.3f}")
    if controls:
        raise ValueError(f"missing control {controls}")

    profile = next(r for r in read(DATA / "profile.csv") if int(r["order"]) == 128)
    weights = [number(profile, k) for k in ("mean", "first", "second")]
    largest = 0.0
    print("RMS in mV/m. Percent differences relative to integrated total.")
    print(
        "case leg start rings | paired API integrated %diff | raw axial integrated | omitted | ring angle approach"
    )
    for label, count in LEVELS.items():
        spans = expected(label)
        impedance = phasor(read(DATA / f"{label}.csv")[0], "Z")
        for r in read(folder / f"{label}.csv"):
            check_result(r)
            side, start, n = r["leg"], number(r, "start_m"), int(r["rings"])
            if int(r["last"]) - int(r["first"]) + 1 != count or r["case"] != label:
                raise ValueError("wrong case or panel count")
            if abs(phasor(r, "Z") / impedance - 1) > 1e-7:
                raise ValueError("check the 50 mm support geometry")
            spans.remove((side, start, n))
            rows = integrated(label, side, start)
            axial, _, total = reference.norms(rows)
            a, b, _, pair, _, _ = reference.scores(rows, weights)
            paired = hypot(a, b, pair)
            fine = sparse(label, side, start, 2 * n)
            for key, value in fine.items():
                largest = max(largest, abs(number(r, key) - value))
            api = number(r, "total_v_m")

            def show(keys):
                return reference.show([number(r, k + "_v_m") for k in keys], 1000)

            print(
                label,
                side,
                start,
                2 * n,
                "|",
                reference.show([paired, api, total], 1000),
                f"{100 * (api / total - 1):+.3f}",
                "|",
                show(("raw_axial", "axial")),
                f"{1000 * axial:.6g}",
                "|",
                show(("omitted",)),
                "|",
                show(("ring_change", "angle_change", "approach_change")),
            )
        if spans:
            raise ValueError(f"missing {spans}")
    print(f"Largest raw discrepancy with the same modal samples {largest:.4g} V/m")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE)
    assess(parser.parse_args().folder)
