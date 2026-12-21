"""Replay the line comparisons with the standard library."""

import csv
from math import acosh, isfinite, pi, tau
from pathlib import Path
import sys

FREQ = 7.1e6
PRIMARY = ("primary", 20, 26, 2)
REFERENCE = ("transverse", 0, 0, 0)


def record(material, case, gamma, zc, residual=0, common=0, condition=0):
    mesh, a, b, inset = case
    return dict(
        material=material,
        mesh=mesh,
        first_m=a,
        second_m=b,
        inset_m=inset,
        alpha_np_m=gamma.real,
        beta_rad_m=gamma.imag,
        Z_re=zc.real,
        Z_im=zc.imag,
        rms=residual,
        common_rms=common,
        condition=condition,
    )


def relative(measured, expected):
    return tuple(abs(a / b - 1) for a, b in zip(measured, expected, strict=True))


def difference(coated, bare):
    return tuple(a - b for a, b in zip(coated, bare, strict=True))


def check(rows, *, bare_only=False, controls=True):
    materials = ("bare",) if bare_only else ("bare", "coated")
    cases = {REFERENCE, PRIMARY}
    if controls:
        cases.update((mesh, 20, 26, 2) for mesh in ("axial", "angular", "order"))
        cases.update(
            ("primary", a, b, d) for a, b in ((20, 26), (20, 35), (26, 35)) for d in (2, 4)
        )
    data = {m: {} for m in materials}
    attenuation = {m: {} for m in materials}
    for row in rows:
        m = row["material"]
        key = (row["mesh"], *(int(row[k]) for k in ("first_m", "second_m", "inset_m")))
        if m not in data or key not in cases or key in data[m]:
            raise ValueError(f"unexpected or duplicate case {m} {key}")
        if not all(isfinite(float(v)) for k, v in row.items() if k not in ("material", "mesh")):
            raise ValueError(f"nonfinite entry for {m} {key}")
        if not (0 <= float(row["rms"]) < 5e-4 and 0 <= float(row["common_rms"]) < 1e-6):
            raise ValueError(f"poor differential wave fit for {m} {key}")
        beta = float(row["beta_rad_m"])
        zc = complex(float(row["Z_re"]), float(row["Z_im"]))
        if beta <= 0 or zc.real <= 0:
            raise ValueError(f"unphysical line parameters for {m} {key}")
        data[m][key] = tau * FREQ / beta, zc
        attenuation[m][key] = float(row["alpha_np_m"])

    for m, values in data.items():
        if set(values) != cases:
            raise ValueError(f"missing cases for {m}: {cases - values.keys()}")
        target = values[REFERENCE]
        if (
            m == "bare"
            and max(relative(target, (tau * 299.8e6 / 6.283185308, 376.73 * acosh(25) / pi)))
            > 1e-10
        ):
            raise ValueError("bare reference disagrees with the analytic TEM solution")
        speed, zc = values[PRIMARY]
        print(f"{m:>6}  {speed / 1e6:.6f} Mm/s,  {zc:.6f} Ω")
        alpha = attenuation[m]
        print(f"        α fit {alpha[PRIMARY]:.5g} Np/m, transverse {alpha[REFERENCE]:.5g} Np/m")
        movement = [
            relative(pair, values[PRIMARY]) for key, pair in values.items() if key != REFERENCE
        ]
        if controls:
            dv, dz = map(max, zip(*movement, strict=True))
            print(f"        largest movements in speed {dv:.3g} and Zc {dz:.3g}")
        for key, pair in values.items():
            if key != REFERENCE and max(relative(pair, values[PRIMARY])) >= 1e-3:
                raise ValueError(f"large control movement for {m} {key}")
            if max(relative(pair, target)) >= 2e-3:
                raise ValueError(f"large difference from transverse for {m} {key}")

    if not bare_only:
        shift, target = (
            difference(data["coated"][key], data["bare"][key]) for key in (PRIMARY, REFERENCE)
        )
        dv, dz = relative(shift, target)
        print(f"Coated minus bare  {shift[0] / 1e6:.6f} Mm/s,  {shift[1]:.6f} Ω")
        print(f"Relative errors in the changes  {dv:.4%},  {dz:.4%}")
        if not max(dv, dz) < 0.05:
            raise ValueError("failed to reproduce the coating shift")


if __name__ == "__main__":
    source = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name("results.csv")
    with source.open(newline="") as stream:
        check(csv.DictReader(stream))
