"""Read the original dot coordinates without any predicted admittances."""

import csv
from pathlib import Path

from ..loop.read import landmark, read

HERE = Path(__file__).resolve().parent
LANDMARKS = HERE.parents[2] / "experiments/lab/independent/landmarks.csv"


def dots(load):
    """Yield plot, x and ordinate in mS, keeping flank points separate."""
    if load == "bare":
        return
    if load == "jacket":
        with LANDMARKS.open() as stream:
            for row in csv.DictReader(stream):
                if row["source"] == "OSU" and row["figure"] in ("6", "7"):
                    yield row["component"], float(row["x"]), float(row["read_mS"])
        return
    for plot, observations in read()[load].items():
        for x, y in observations:
            yield plot, x, y
    if load == "high":
        for x, y in read("flanks.csv")[load]["G"]:
            yield "flank", x, y


def observed_zero(load):
    if load == "jacket":
        with LANDMARKS.open() as stream:
            (point,) = (
                r
                for r in csv.DictReader(stream)
                if (r["source"], r["figure"], r["feature"]) == ("OSU", "7", "near_zero")
            )
        return float(point["x"])
    return landmark(read()[load])


def probe(load):
    if load in ("jacket", "bare"):
        return observed_zero("jacket")
    (x,) = (x for plot, x, _ in dots(load) if plot == "G")
    return x


def allowances(load, plot):
    """Graph reading sensitivities only, in x and mS."""
    if load == "jacket":
        with LANDMARKS.open() as stream:
            (dxdy,) = {
                (float(r["dx"]), float(r["dy_mS"]))
                for r in csv.DictReader(stream)
                if r["source"] == "OSU"
                and r["figure"] in ("6", "7")
                and r["component"] == plot
            }
        return dxdy
    return 0.012, 0.08 if load in ("empty", "ptfe") else 0.2


def window(load):
    """Independent solves at offsets already identified by the plot readers."""
    if load == "jacket":
        for plot, x, _ in dots(load):
            dx, _ = allowances(load, plot)
            yield x - dx
            yield x + dx
    elif load == "high":
        from ..loop.components import EXTRA

        yield from EXTRA
    else:
        raise ValueError(f"no frequency window for {load}")
