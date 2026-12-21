"""Replay convergence, power, derivative and transparent checks without a solver."""

import argparse
import json
from math import isclose, isfinite
from pathlib import Path

HERE = Path(__file__).resolve().parent
BARE = HERE.parents[1] / "assembly" / "feed" / "fine.json"
ORDER = ("pilot", "quadrature", "rim", "spacing", "fine")


def z(row):
    return complex(*row["impedance_ohm"])


def values(data):
    row = data["coated"]
    return {
        "bare_Z": z(data["bare"]),
        "coated_Z": z(row),
        "change": complex(*data["change_ohm"]),
        "Fz": complex(*row["Fz_V"]),
        "heat": row["heat_W"],
        "radiation": row["radiated_W"],
        "slope": complex(*data["slope"][-1]["centered_ohm"]),
    }


def relative(a, b):
    return abs(a - b) / abs(b)


def balance(row):
    return (row["radiated_W"] + row["heat_W"]) / row["accepted_W"] - 1


def flux_balance(row):
    return (row["radiated_W"] + row["flux_W"]) / row["accepted_W"] - 1


def read(grid):
    data = json.loads((HERE / f"{grid}.json").read_text())
    output = values(data)
    if not all(isfinite(abs(x)) for x in output.values()):
        raise ValueError(f"{grid} contains a nonfinite prediction")
    if abs(output["coated_Z"] - output["bare_Z"] - output["change"]) > 1e-10:
        raise ValueError(f"{grid} change fails subtraction")
    for case in ("bare", "coated", "transparent"):
        row = data[case]
        if not isclose(0.5 * (1 / z(row)).real, row["accepted_W"], rel_tol=1e-12):
            raise ValueError(f"{grid} {case} has the wrong power normalization")
    if not output["heat"] > 0 or not output["radiation"] > 0:
        raise ValueError(f"{grid} violates passivity")
    return data


def check(grid, data, reference):
    prediction = values(data)
    loaded = data["coated"]
    same = data["transparent"]
    previous = complex(*json.loads(BARE.read_text())["air"]["impedance"][1][1])
    derivative = data["slope"]
    error = relative(prediction["slope"], complex(*derivative[-1]["reaction_ohm"]))
    # For a reciprocal nonmagnetic jacket the bilinear variation involves
    # E·E. Its magnitude is bounded by the loss integral with E*·E.
    limit = 2 * loaded["heat_W"] * abs(z(loaded)) ** 2 / 0.05
    controls = {
        "balance": balance(loaded),
        "flux_balance": flux_balance(loaded),
        "flux_vs_heat": relative(loaded["flux_W"], loaded["heat_W"]),
        "transparent_Z": relative(z(same), prediction["bare_Z"]),
        "transparent_microohm": abs(z(same) - prediction["bare_Z"]) * 1e6,
        "transparent_flux": flux_balance(same),
        "transparent_heat": same["heat_W"] / loaded["heat_W"],
        "earlier_bare_Z": relative(prediction["bare_Z"], previous),
        "source_null": data["source_null_error"],
        "matrix_balance": loaded["matrix_balance"],
        "slope_vs_reaction": error,
        "slope_vs_bound": abs(prediction["slope"]) / limit,
    }
    if len(derivative) > 1:
        controls["slope_step"] = relative(
            complex(*derivative[0]["centered_ohm"]), prediction["slope"]
        )
    print(grid, data["unknowns"], "unknowns")
    print(
        "  relative changes (ppm)",
        " ".join(f"{k}={1e6 * relative(v, reference[k]):.5f}" for k, v in prediction.items()),
    )
    print("  controls", " ".join(f"{k}={v:.4g}" for k, v in controls.items()))
    return controls


def junction_control(pilot):
    pinned = json.loads((HERE / "junction.json").read_text())
    for label, data in (("correct", pilot), ("pinned", pinned)):
        loaded = data["coated"]
        print(
            f"Junction {label}, Z={z(loaded):.7g} Ω, balance={balance(loaded):.4g}, "
            f"heat error from flux={relative(loaded['flux_W'], loaded['heat_W']):.5%}, "
            f"transparent miss={abs(z(data['transparent']) - z(pilot['bare'])):.6g} Ω"
        )


def replay(names):
    records = {name: read(name) for name in names}
    final = names[-1]
    reference = values(records[final])
    print("Reference", final)
    for k, v in reference.items():
        print(f"  {k} {v:.10g}")
    for name, data in records.items():
        summary = check(name, data, reference)
        if name == final:
            if abs(summary["balance"]) >= 0.001:
                raise ValueError("power imbalance exceeds the protocol")
            if summary["slope_vs_bound"] > 1:
                raise ValueError("predicted slope exceeds the loss bound")
    if "pilot" in records:
        junction_control(records["pilot"])


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("grids", nargs="*", help="Record names, last is reference")
    replay(cli.parse_args().grids or ORDER)
