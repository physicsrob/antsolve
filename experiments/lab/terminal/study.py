"""Measure the transfer of diagnostic port models across resonance."""

from pathlib import Path

import numpy as np
from scipy.optimize import least_squares

from ..delta.check import wide, write
from ..delta.curves import HERE as DATA, MHZ, read, tracks

HERE = Path(__file__).resolve().parent
LOW, HIGH = 0.3, 0.59
SPLIT = 0.45
PLOTS = ("burke", "miller_burke", "jiao", "peters_richmond")
MODELS = (
    "base",
    "s",
    "sr",
    "sl",
    "sc",
    "src",
    "srlc",
    *(f"{prefix}t{ohms}" for prefix in ("", "s") for ohms in (50, 75, 100, 150)),
)
PARAMETERS = {
    "s": (1.0, 0.9, 1.1),
    "r": (0.0, 0.0, 25.0),
    "l": (0.0, 0.0, 10.0),
    "c": (0.0, 0.0, 2.0),
    "t": (0.0, -100.0, 100.0),
}


class Port:
    def __init__(self):
        curve = wide(DATA, tracks(DATA)["sheet"])
        self.grid = np.array(curve.x)
        self.polynomials = np.asarray([curve._cubic(i) for i in range(len(self.grid) - 1)])
        for x in self.grid:
            if abs(curve(x) - self.response(np.array([x]))[0]) > 1e-10:
                raise ValueError("interpolation error at a recorded frequency")

    def response(self, x, *, s=1.0, r=0.0, inductance=0.0, c=0.0, t=0.0, line=50.0):
        """Admittance in mS. R in ohms, L in nH, C in pF, t in ps."""
        y = np.asarray(x) * s
        if y.min() < self.grid[0] or y.max() > self.grid[-1]:
            raise ValueError("outside simulation band")
        idx = np.searchsorted(self.grid, y).clip(1, len(self.grid) - 1) - 1
        a, b, e, d = self.polynomials[idx].T
        h = y - self.grid[idx]
        z = 1000 * (((a * h + b) * h + e) * h + d)
        omega = 2 * np.pi * x * MHZ * 1e-3
        seen = 1 / (z + r + 1j * omega * inductance) + 1j * omega * c / 1000
        if t:
            jtan = 1j * np.tan(omega * t / 1000)
            seen = (seen + jtan / line) / (1 + line * jtan * seen)
        return 1000 * seen

    def ordinates(self, x, real, **values):
        values["inductance"] = values.pop("l", 0.0)
        z = self.response(x, **values)
        return np.where(real, z.real, z.imag)

    def fit(self, x, real, y, name):
        if name == "base":
            return {}
        keys = [k for k in PARAMETERS if k in name]
        p0, low, high = np.array([PARAMETERS[k] for k in keys]).T
        fixed = {"line": float(name.split("t")[1])} if "t" in keys else {}

        def residual(p):
            return self.ordinates(x, real, **dict(zip(keys, p)), **fixed) - y

        # Work on the physical intervals, including one interior start.
        fits = [
            least_squares(
                residual,
                start,
                bounds=(low, high),
                x_scale=high - low,
                ftol=1e-12,
                xtol=1e-12,
                gtol=1e-12,
            )
            for start in (p0, (high + low) / 2)
        ]
        sol = min(fits, key=lambda v: v.cost)
        if not sol.success:
            raise RuntimeError(sol.message)
        return {**dict(zip(keys, sol.x)), **fixed}


def rms(x):
    return np.sqrt(np.mean(x**2))


def markers(plot):
    source = "paper" if plot == "peters_richmond" else "fixture"
    rows = read(DATA.parent / source / f"{plot}.csv")
    chosen = [r for r in rows if LOW <= float(r["length_over_lambda"]) <= HIGH]
    x, y, dx, dy = np.array(
        [[float(r[k]) for k in ("length_over_lambda", "read_mS", "dx", "dy_mS")] for r in chosen]
    ).T
    return x, np.array([r["component"] == "G" for r in chosen]), y, dx, dy


def calculate(port, plot):
    x, real, y, dx, dy = markers(plot)
    learn = x <= SPLIT
    for model in MODELS:
        fit = port.fit(x[learn], real[learn], y[learn], model)
        residual = port.ordinates(x, real, **fit) - y
        xx = x[:, None] + dx[:, None] * np.linspace(-1, 1, 257)
        v = port.ordinates(xx.ravel(), np.repeat(real, 257), **fit).reshape(xx.shape)
        # This dense sample records observed overlap. No continuous bound is claimed.
        miss = np.maximum(0.0, np.maximum(v.min(1) - y, y - v.max(1)) - dy - 0.05)
        yield dict(
            plot=plot,
            model=model,
            **{k: fit.get(k, PARAMETERS[k][0]) for k in PARAMETERS},
            training_rms=rms(residual[learn]),
            test_rms=rms(residual[~learn]),
            test_G=rms(residual[~learn & real]),
            test_B=rms(residual[~learn & ~real]),
            train_misses=sum(miss[learn] > 0),
            test_misses=sum(miss[~learn] > 0),
            worst_miss=max(miss[~learn]),
        )


def controls(port):
    x, real, *_ = markers("burke")
    for name, params in [
        ("src", dict(s=0.988, r=4.1, c=0.23)),
        ("st75", dict(s=1.006, t=17.0, line=75.0)),
        ("srlc", dict(s=1.003, r=8.0, c=0.3, l=2.5)),
    ]:
        y = port.ordinates(x, real, **params)
        fit = port.fit(x[x <= SPLIT], real[x <= SPLIT], y[x <= SPLIT], name)
        if max(abs(params[k] - fit[k]) for k in params) > 1e-5:
            raise ValueError("parameter recovery failed", name, fit)
        if max(abs(port.ordinates(x, real, **fit) - y)) > 1e-6:
            raise ValueError("prediction error")


if __name__ == "__main__":
    port = Port()
    controls(port)
    rows = [row for plot in PLOTS for row in calculate(port, plot)]
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Update stored fit results")
    if parser.parse_args().write:
        write(HERE / "scores.csv", rows)
    else:
        prior = read(HERE / "scores.csv")
        for saved, fresh in zip(prior, rows, strict=True):
            for key, value in fresh.items():
                if key in {"model", "plot"}:
                    ok = saved[key] == value
                else:
                    ok = abs(float(saved[key]) - value) < 0.0001
                if not ok:
                    raise ValueError((key, saved[key], value))
    for row in rows:
        if row["model"] not in {"base", "s", "src", "srlc", "st150"}:
            continue
        print(
            row["plot"],
            row["model"],
            *(f"{v:.3f}" for v in list(row.values())[2:11]),
            row["train_misses"],
            row["test_misses"],
        )
