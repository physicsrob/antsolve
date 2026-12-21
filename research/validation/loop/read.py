"""Convert selected marker centers on Tulyathan's native scans to graph coordinates."""

import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent


def coordinate(row):
    # Map into the skewed frame by bilinear interpolation between its four corners.
    def corner(key):
        x, y = row[key].split()
        return int(x), int(y)

    lt, rt, lb, rb = map(
        corner, ("left_top", "right_top", "left_bottom", "right_bottom")
    )
    x, y = (int(row[key]) for key in ("x_marker", "y_marker"))
    u = v = 0.5
    for _ in range(6):
        left = lt[0] + v * (lb[0] - lt[0])
        right = rt[0] + v * (rb[0] - rt[0])
        u = (x - left) / (right - left)
        top = lt[1] + u * (rt[1] - lt[1])
        bottom = lb[1] + u * (rb[1] - lb[1])
        v = (y - top) / (bottom - top)
    # Register to the nearest labeled ticks. The scanned frames and the actual
    # ticks differ by a few pixels, especially in the high-permittivity cases.
    x_one = (int(row["x_tick_one"]) - lb[0]) / (rb[0] - lb[0])
    zero = (int(row["y_zero"]) - lt[1]) / (lb[1] - lt[1])
    wide = row["load"] in ("empty", "ptfe")
    return 1 + (u - x_one) * (1.4 if wide else 0.9), (zero - v) * (10 if wide else 25)


def read(file="markers.csv"):
    observations = {}
    with (HERE / file).open() as f:
        for row in csv.DictReader(f):
            data = observations.setdefault(row["load"], {"G": [], "B": []})
            data[row["plot"]].append(coordinate(row))
    return observations


def landmark(data):
    points = data["B"]
    if len(points) == 1:
        ((x, y),) = points
        if abs(y) > 0.25:
            raise ValueError(
                "selected point is too far from zero to call a near-zero marker"
            )
        return x
    (x0, b0), (x1, b1) = points
    if not (x0 < x1 and b0 > 0 > b1):
        raise ValueError("markers no longer bracket descending crossing")
    return x0 + (x1 - x0) * b0 / (b0 - b1)


if __name__ == "__main__":
    readings = read()
    bare = landmark(readings["empty"])
    for name, data in readings.items():
        x = landmark(data)
        print(name, f"L/lambda ~ {x:.4f}, change {(x / bare - 1):+.1%}")
        for component, points in data.items():
            for position, value in points:
                print(f"  {component} at {position:.4f} is {value:.2f} mS")
