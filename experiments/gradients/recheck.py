"""Independent PyNEC perturbations for derivatives and design robustness."""

import csv

import numpy as np
import PyNEC

from ..reference.engine import prepare
from ..reference.models import RESULTS, F, Model, Wire, dipole


def evaluate(m):
    c = prepare(PyNEC, m)
    c.rp_card(0, 1, 1, 0, 0, 0, 0, 90.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    z = c.get_input_parameters(0).get_impedance()[0]
    g = c.get_radiation_pattern(0).get_gain()[0, 0]
    return z, g


def two_port(spacing, resistance, reactance, amplitude, phase):
    wires = tuple(Wire(i, 21, (x, 0, -0.25), (x, 0, 0.25)) for i, x in enumerate((0.0, spacing), 1))
    return Model(
        wires,
        ((1, 11, 1.0), (2, 11, amplitude * np.exp(1j * phase))),
        loads=((4, 2, 11, 11, resistance, reactance, 0.0),),
    )


def reflection(z):
    return abs((z - 50) / (z + 50)) ** 2


def numeric(row, relative):
    key = row["variable"]
    delta = float(row["value"]) * relative

    def sample(change):
        if row["length"]:
            args = dict(length=float(row["length"]), radius=0.001)
            args[key] += change
            z, g = evaluate(dipole(**args))
        else:
            args = dict(spacing=0.2, resistance=10.0, reactance=5.0, amplitude=0.8, phase=0.9)
            args[key] += change
            z, g = evaluate(two_port(**args))
        return dict(R=z.real, X=z.imag, mismatch=reflection(z), forward_gain_linear=10 ** (g / 10))[
            row["objective"]
        ]

    return (sample(delta) - sample(-delta)) / (2 * delta)


def derivatives():
    with (RESULTS / "gradients.csv").open() as f:
        for row in csv.DictReader(f):
            if row["order"] != "legacy":
                continue
            expected = float(row["adjoint"])
            entry = {k: row[k] for k in ("objective", "length", "variable", "value", "adjoint")}
            for exp in [4, 5, 6]:
                v = numeric(row, 10.0 ** (-exp))
                entry[f"pynec_{exp}"] = v
                entry[f"relative_{exp}"] = abs(v - expected) / max(1e-12, abs(expected))
            yield entry


def recheck():
    rng = np.random.default_rng(688)
    with (RESULTS / "optimization.csv").open() as f:
        records = list(csv.DictReader(f))
    for name in ["dipole", "yagi"]:
        designs = [r for r in records if r["example"] == name]
        for test, points in [
            ("frequency", np.linspace(0.9, 1.1, 101)),
            ("dimensions", np.ones(256)),
        ]:
            for i, freq in enumerate(points):
                n = 1 if name == "dipole" else 3
                ratios = (
                    rng.uniform(0.99, 1.01, 2 * n - 1)
                    if test == "dimensions"
                    else np.ones(2 * n - 1)
                )
                for state, row in zip(("initial", "final"), designs, strict=True):
                    x = np.array(list(map(float, row["centers_m"].split())))
                    lengths = np.array(list(map(float, row["lengths_m"].split()))) * ratios[:n]
                    x = np.r_[0, np.cumsum(np.diff(x) * ratios[n:])]
                    wires = tuple(
                        Wire(k + 1, 21, (u, 0, -v / 2), (u, 0, v / 2))
                        for k, (u, v) in enumerate(zip(x, lengths, strict=True))
                    )
                    model = Model(wires, ((1 if n == 1 else 2, 11, 1.0),), f=F * freq)
                    z, g = evaluate(model)
                    mismatch = reflection(z)
                    yield dict(
                        example=name,
                        study=test,
                        index=i,
                        state=state,
                        frequency_mhz=model.f,
                        lengths_m=" ".join(map(str, lengths)),
                        centers_m=" ".join(map(str, x)),
                        R=z.real,
                        X=z.imag,
                        mismatch=mismatch,
                        gain_dbi=g,
                        realized_dbi=g + 10 * np.log10(1 - mismatch),
                    )


if __name__ == "__main__":
    for name, fn in [("reference_gradients", derivatives), ("robustness", recheck)]:
        with (RESULTS / (name + ".csv")).open("w") as f:
            for i, r in enumerate(fn()):
                if i == 0:
                    w = csv.DictWriter(f, r.keys())
                    w.writeheader()
                w.writerow(r)
