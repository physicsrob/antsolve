"""Replay the signed rod currents and compare modal magnitudes. Standard library only."""

import argparse
import csv
import math
from pathlib import Path
from statistics import mean

from .probe import AMPLITUDE, GAP, HERE, observations
from .rods import HEIGHT, cuts

SOLVERS = ("nec2", "opennec", "default")
NAMES = ("common_mA_V", "differential_mA_V")


def modes(first, second):
    """Signed, upward leg currents. Order the driven wire first."""
    return ((first + second) / 2, (first - second) / 2)


def variants(method, case):
    common = ("nominal", "fine", "short", "long")
    if method == "default":
        return common + ("angular",) + (("tight", "wide") if case == "folded250" else ())
    return common + ("coarse",)


def records(path):
    wanted = {
        (s, v, c, p) for c in HEIGHT for p, _ in cuts(c) for s in SOLVERS for v in variants(s, c)
    }
    values, ports = {}, {}
    with path.open() as src:
        for row in csv.DictReader(src):
            s, v, c = row["solver"], row["variant"], row["case"]
            p = float(row["beta_z_rad"])
            key = (s, v, c, p)
            if key not in wanted or key in values:
                raise ValueError(f"unexpected or duplicate rod reading {key}")
            readings = tuple(
                float(row[k])
                for k in (
                    "R_ohm",
                    "X_ohm",
                    "power_ratio",
                    "sparse_ratio",
                    "I1_re_mA_V",
                    "I1_im_mA_V",
                    "I2_re_mA_V",
                    "I2_im_mA_V",
                )
            )
            if not all(map(math.isfinite, readings)):
                raise ValueError("nonfinite reading")
            r, x, fine, coarse, a, b, d, e = readings
            if r <= 0 or min(fine, coarse) <= 0:
                raise ValueError("nonpositive power")
            if ports.setdefault(key[:3], (r, x, fine, coarse)) != readings[:4]:
                raise ValueError("inconsistent port data")
            values[key] = modes(complex(a, b), complex(d, e))
    if values.keys() != wanted:
        raise ValueError("missing rod reading")
    return values, ports


def gap_check():
    for case, (x, y, z) in GAP.items():
        reading = AMPLITUDE[case].read(x, y)
        # A scale sanity check only. The endpoints merge with the right axes.
        if abs(reading * z / 1000 - 1) >= 0.1:
            raise ValueError("driven-leg scale disagrees with published input impedance")


def table(values):
    for (c, p), legs, _ in observations():
        for i, measured in enumerate(modes(*legs)):
            yield dict(
                case=c,
                beta_z_rad=p,
                z_mm=round(1000 * dict(cuts(c))[p], 6),
                quantity=NAMES[i],
                measured=round(abs(measured), 6),
                **{s: round(abs(values[s, "nominal", c, p][i]), 6) for s in SOLVERS},
            )


def transfer_error(s, key, mode, observed, values, ports):
    """Compare the dimensionless magnitude relative to each trace's own driven current."""
    c, p = key
    r, x = ports[s, "nominal", c][:2]
    ratio = abs(values[s, "nominal", c, p][mode]) * math.hypot(r, x)
    return abs(ratio - abs(observed) * GAP[c][2]) / 1000


def summary(values, ports):
    raw = list(observations())
    for case in (*HEIGHT, "all"):
        samples = [
            (key, modes(*pair), delta) for key, pair, delta in raw if case in ("all", key[0])
        ]
        print(
            case,
            "max reading sensitivity",
            round(max(t[2] for t in samples), 4),
            "mA/V",
        )
        for mode, name in enumerate(NAMES):
            print(
                name,
                "MAE, complex MAE, MAE per drive ampere, max mesh, max source width, max angular, max bend",
            )
            for s in SOLVERS:
                errors, complex_errors, normalized = [], [], []
                checks = [[], [], [], []]
                for (c, p), meas, _ in samples:
                    nominal = values[s, "nominal", c, p][mode]
                    errors.append(abs(abs(nominal) - abs(meas[mode])))
                    complex_errors.append(abs(nominal - meas[mode]))
                    normalized.append(transfer_error(s, (c, p), mode, meas[mode], values, ports))
                    for j, test in enumerate(
                        (
                            ("fine", "coarse"),
                            ("short", "long"),
                            ("angular",),
                            ("tight", "wide"),
                        )
                    ):
                        for v in test:
                            if (s, v, c, p) in values:
                                checks[j].append(abs(values[s, v, c, p][mode] - nominal))
                print(
                    s,
                    f"{mean(errors):.5f} {mean(complex_errors):.5f} {mean(normalized):.5f}",
                    " ".join(f"{max(col):.5f}" if col else "—" for col in checks),
                )
    for s in SOLVERS:
        subset = [port for (solver, v, c), port in ports.items() if solver == s]
        print(
            s,
            "max relative power error, max step",
            max(abs(p - 1) for _, _, p, _ in subset),
            max(abs(p - q) for _, _, p, q in subset),
        )


def run(src, out=None):
    gap_check()
    values, ports = records(src)
    rows = list(table(values))
    if out:
        with out.open("x", newline="") as target:
            writer = csv.DictWriter(target, list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
    else:
        with (HERE / "comparison.csv").open() as stream:
            for original, expected in zip(csv.DictReader(stream), rows, strict=True):
                if original != {k: str(v) for k, v in expected.items()}:
                    raise ValueError("comparison table disagrees with raw legs")
    summary(values, ports)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("src", nargs="?", type=Path, default=HERE / "rods.csv")
    parser.add_argument("--out", type=Path)
    run(**vars(parser.parse_args()))
