"""Check guided-mode resolution and power balance from saved data using only the standard library."""

import csv
from math import isfinite
from pathlib import Path

HERE = Path(__file__).parent
MODES = {
    ("equal", "differential"),
    ("equal", "common"),
    ("unequal", "differential"),
    ("unequal", "common"),
    ("lossy", "differential"),
}
LIMITS = dict(p=2e-6, ratio=2e-4, attenuation=2e-4)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open(newline="") as file:
        for row in csv.DictReader(file):
            for k in row.keys() - {"case", "mode", "level"}:
                row[k] = float(row[k])
                require(isfinite(row[k]), f"{path} non-finite {k}")
            yield row


def quantities(row):
    p = complex(row["p_re"], row["p_im"])
    current = complex(row["ratio_re"], row["ratio_im"])
    require(p.real > 1 and current.real != 0, "not a bound mode")
    require((current.real < 0) == (row["mode"] == "differential"), "current parity")
    if row["case"] == "equal":
        require(abs(abs(current.real) - 1) < 1e-8, "equal-wire symmetry")
    answer = dict(p=p, ratio=current)
    if row["case"] == "lossy":
        require(p.imag < 0, "attenuation must be positive")
        answer["attenuation"] = -0.15 * p.imag
    else:
        require(p.imag == current.imag == 0, "lossless mode has imaginary part")
    return answer


def replay(directory=HERE):
    modes = {level: {} for level in ("coarse", "medium", "fine", "moved")}
    for name in ("results.csv", "refinement.csv"):
        for row in read(directory / name):
            level, key = row["level"], (row["case"], row["mode"])
            require((level == "fine") == (name == "results.csv"), "wrong level")
            require(key not in modes[level], f"duplicate {level} {key}")
            modes[level][key] = quantities(row)
            if level in ("fine", "moved"):
                for field in (
                    "axial",
                    "transverse",
                    "normal",
                    "current_error",
                    "mode_error",
                    "reciprocal_error",
                ):
                    require(0 <= row[field] < 1e-7, f"{level} {key} {field}")
    for level, values in modes.items():
        require(values.keys() == MODES, f"incomplete {level}")
    for level in ("medium", "moved"):
        changes = dict.fromkeys(LIMITS, 0)
        for key, fine in modes["fine"].items():
            for metric, value in fine.items():
                error = abs((modes[level][key][metric] - value) / value)
                changes[metric] = max(changes[metric], error)
                require(error < LIMITS[metric], f"{level} {key} {metric} {error}")
        print(f"{level} vs fine  " + "  ".join(f"{k} {v:.3g}" for k, v in changes.items()))

    alpha = modes["fine"]["lossy", "differential"]["attenuation"]
    estimates = []
    records = list(read(directory / "power.csv"))
    require([r["order"] for r in records] == [10, 16, 24, 32], "missing power check")
    for r in records:
        require(r["heat1"] > 0 and r["heat2"] > 0, "nonpositive jacket loss")
        flux = r["air"] + r["jacket1"] + r["jacket2"]
        require(flux > 0 and alpha == r["attenuation"], "flux or attenuation mismatch")
        estimate = (r["heat1"] + r["heat2"]) / (2 * flux)
        require(abs(estimate / r["flux_attenuation"] - 1) < 1e-12, "power arithmetic")
        estimates.append(estimate)
    error = max(abs(estimate / alpha - 1) for estimate in estimates[-2:])
    require(error < 1e-7, f"lossy power error {error}")
    print(f"Power balance, last two refinements  {error:.3g}")


if __name__ == "__main__":
    replay()
