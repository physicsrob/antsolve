"""Reconstruct the minimum and the separate tip capacitance test without SciPy."""

from argparse import ArgumentParser
from collections import defaultdict
from csv import DictReader
from hashlib import sha256
from math import isfinite, log10, pi, sin
from pathlib import Path
from struct import unpack_from

HERE = Path(__file__).resolve().parent
HASH = "8070dc38910fbd8511eda35adc9196fbe72f9510a30dba008cb6f91d85139216"
CONTINUUM = 2187.47
H = 31.25


def require(condition, label):
    if not condition:
        raise ValueError(label)


def project(path):
    """Read only the grid records and snap flag in the cited example file."""
    data = path.read_bytes()
    require(sha256(data).hexdigest() == HASH, "different version of the public example")
    for axis, n in zip("xyz", (70, 69, 105)):
        name = axis.encode() + b"Grid\0"
        start = data.index(name) + len(name)
        require(unpack_from("<8I", data, start) == (3, 0, n, 2, n, 1, 1, 1), name)
        coords = [v * 1000 for v in unpack_from(f"<{n}d", data, start + 32)]
        step = min(y - x for x, y in zip(coords, coords[1:]))
        target = (0, H) if axis == "z" else (1.17, 2.20)
        nearest = [min(coords, key=lambda v: abs(v - u)) for u in target]
        print(axis, n, "coordinates, smallest spacing", round(step, 7), "mm, nearest", nearest)
        if axis == "z":
            require(
                max(abs(v - (i - 52) * H / 10) for i, v in enumerate(coords)) < 1e-9, "axial grid"
            )
        else:
            scale = 0.1 if axis == "x" else 0.099875
            require(
                max(abs(v - i * scale) for i, v in zip((12, 22), nearest)) < 1e-9, "radial scale"
            )
    name = b"snapPEC\0"
    require(unpack_from("<3I", data, data.index(name) + len(name)) == (2, 1, 1), "snap flag")


def read(path):
    with path.open(encoding="utf-8", newline="") as f:
        for row in DictReader(f):
            r = {k: v if k in ("case", "region") else float(v) for k, v in row.items()}
            require(all(isfinite(v) for v in r.values() if not isinstance(v, str)), "nonfinite")
            yield r


def valley(rows):
    """Reconstruct the three parabolic steps directly from the sampled complex waves."""
    require(len(rows) == 9, "need three triplets")
    center = 2.16
    for i, step in enumerate((0.04, 0.004, 0.0002)):
        sample = rows[3 * i : 3 * i + 3]
        for offset, r in zip((-step, 0, step), sample):
            require(abs(r["GHz"] - center - offset) < 1e-9, "wrong frequency or stale bracket")
        lo, mid, hi = (r["gamma_re"] ** 2 + r["gamma_im"] ** 2 for r in sample)
        require(lo + hi > 2 * mid, "not a local bowl")
        center += step * (lo - hi) / (2 * (lo + hi - 2 * mid))
    require(0 < mid < min(lo, hi), "unbracketed minimum")
    return center * 1000, 10 * log10(mid)


def fields(folder):
    groups = defaultdict(list)
    errors = []
    for r in read(folder / "fields.csv"):
        groups[r["case"]].append(r)
        require(0 < r["flux"] <= 1, "outward flux")
        errors.append(abs(r["flux"] + r["gamma_re"] ** 2 + r["gamma_im"] ** 2 - 1))
    require(max(errors) < 1e-9, "power")
    print(f"{len(errors)} waves, maximum real flux imbalance {max(errors):.3g}")
    values = {}
    for name, rows in groups.items():
        first = rows[0]
        for key in ("cells", "radial", "region", "pin_mm", "wall_mm", "end_mm", "n"):
            require(all(row[key] == first[key] for row in rows), f"{name} changed {key}")
        localized = {"tip", "middle", "both", "feed"}
        if name in ("x", "y"):
            cells = 10
        elif name in localized:
            cells = 80
        else:
            cells = int(name.removeprefix("n").removeprefix("far").removeprefix("fine"))
        require(
            first["cells"] == cells and first["radial"] == (2 if name.startswith("fine") else 1),
            "cuts",
        )
        require(first["end_mm"] == (125 if name.startswith("far") else 93.75), "absorber")
        require(first["region"] == (name if name in localized else "all"), "zone")
        metal = {"x": (1.2, 2.2), "y": (1.1985, 2.19725)}.get(name, (1.17, 2.2))
        require(abs(first["pin_mm"] - metal[0]) + abs(first["wall_mm"] - metal[1]) < 1e-12, "radii")
        values[name], depth = valley(rows)
        print(f"{name:8s} {values[name]:8.3f} MHz   {depth:6.2f} dB")
    require(len(values) == 15, "grid set")
    coarse = values["n10"]
    series = [values["n" + str(n)] for n in (10, 20, 40, 80, 160)]
    require(all(x < y < CONTINUUM for x, y in zip(series, series[1:])), "refinement")
    require(CONTINUUM - series[-1] < 3 and CONTINUUM - coarse > 40, "frequency scale")
    require(
        all(40 < values[t + "80"] - values[t + "10"] < 45 for t in ("n", "far", "fine")),
        "boundary and radial checks",
    )
    require(
        values["tip"] - coarse > 40
        and abs(values["middle"] - coarse) < 2
        and values["feed"] < coarse,
        "localization",
    )
    require(max(abs(values[k] - 2133.33) for k in ("x", "y")) < 4, "lateral comparison")
    y = pi * (CONTINUUM / 1000) * (H / 10) / 299.8
    print(f"Straight-line axial dispersion alone {CONTINUUM * (1 - sin(y) / y):.3f} MHz")

    return values


def static(folder):
    groups = defaultdict(dict)
    for r in read(folder / "static.csv"):
        require(abs(r["charge_pC"] - r["twice_energy_pJ"]) < 1e-9, "charge vs energy")
        group = groups[r["end_mm"], r["radial"]]
        key = r["cells"], r["region"], r["offset_mm"]
        require(key not in group, "duplicate static case")
        group[key] = r["charge_pC"]
    require(set(groups) == {(3 * H, 1), (6 * H, 1), (3 * H, 2)}, "outer shells")
    for key, g in groups.items():
        require(len(g) == 5, "static levels")
        coarse, tip, fine = g[10, "all", 0], g[160, "tip", 0], g[160, "all", 0]
        change = coarse - fine
        slope = (g[160, "all", 0.25] - g[160, "all", -0.25]) / 0.5
        height = change / slope
        fraction = (coarse - tip) / change
        shift = CONTINUUM * height / (H + height)
        require(0.97 < fraction < 1 and 0.73 < height < 0.75, "end charge")
        print(
            f"Box {key} excess {change * 1000:.4f} fF, tip {fraction:.3%}, extra {height:.5f} mm, shift {shift:.2f} MHz"
        )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--project", type=Path)
    cli.add_argument("--folder", type=Path, default=HERE)
    args = cli.parse_args()
    if args.project:
        project(args.project)
    values = fields(args.folder)
    static(args.folder)
    if args.folder == HERE:
        from .plot import draw

        require(draw(values) == (HERE / "tip.svg").read_text(encoding="utf-8"), "stale plot")
