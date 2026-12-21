"""Run full-wave conductor and jacket controls with no parameter fitting."""

import argparse
import csv
from math import pi
from pathlib import Path

from .antenna import Antenna, LENGTH, METAL
from .materials import A, MAGNETIC, SIGMA, cable, clad, copper, debye, numerical, planar


HERE = Path(__file__).resolve().parent
PROBE = 0.422578
BASE = ("sheet", "rod", "copper", "double", "loss", "debye", "both", "low", "high")
EXTRA = ("sheet_cu", "ccs", "thin", "tip_stress")


def frequency(x):
    return x * 299.8e6 / LENGTH


def cases(f):
    z, p = copper(f), planar(f)
    result = {
        "sheet": (2.3, 0.0, 0.0),
        "rod": (2.3, 0.0, 0.0),
        "copper": (2.3, z, p),
        "double": (2.3, 2 * z, 2 * p),
        "loss": (2.3 * (1 - 0.0003j), 0.0, 0.0),
        "debye": (debye(f), 0.0, 0.0),
        "both": (debye(f), z, p),
        "low": (debye(f, 2.26, 0.0003), z, p),
        "high": (debye(f, 2.325, 0.0003), z, p),
        "sheet_cu": (2.3, z, p),
        "ccs": (2.3, clad(f)[0], p),
        "thin": (2.3, clad(f, 0.03)[0], p),
        "tip_stress": (2.3, z, 100 * p),
    }
    return result


def sweep(target):
    fine = target == "refined"
    settings = dict(degree=3, scale=1.25 if fine else 1)
    grid = [i / 100 for i in range(36, 52)] if target == "sweep" else [0.40, PROBE, 0.44, 0.46]
    profiles = []
    for sheet in (True, False):
        model = Antenna(not sheet, **settings)
        for x in grid:
            f = frequency(x)
            picks = BASE
            if target == "probes":
                picks = BASE + EXTRA if x == PROBE else EXTRA[:3]
            if fine:
                picks = ("sheet", "rod", "copper", "both")
            params = cases(f)
            for name in picks:
                if (name.startswith("sheet")) != sheet:
                    continue
                sample = x == PROBE and name in ("copper", "rod", "sheet") and not fine
                obs = model.solve(x, *params[name], sample=sample)
                if sample:
                    for loc, value in enumerate(obs.profile):
                        profiles.append(
                            dict(
                                case=name,
                                x=x,
                                z_over_half=loc / 8,
                                ratio_re=value.real,
                                ratio_im=value.imag,
                            )
                        )
                row = dict(
                    case=name,
                    x=x,
                    G_mS=1000 * obs.y.real,
                    B_mS=1000 * obs.y.imag,
                    metal_uW=1e6 * obs.barrel,
                    tip_uW=1e6 * obs.ends,
                    dielectric_uW=1e6 * obs.jacket,
                    radiated_uW=1e6 * obs.radiation,
                    relative_residual=obs.residual,
                )
                if name in ("rod", "sheet"):
                    row.update(
                        react_mm_re=1000 * obs.length.real,
                        react_mm_im=1000 * obs.length.imag,
                        rms_mm=1000 * obs.rms_length,
                        tip_nm_re=1e9 * obs.tip_length.real,
                        tip_nm_im=1e9 * obs.tip_length.imag,
                        tip_rms_nm=1e9 * obs.tip_rms,
                    )
                else:
                    row.update(
                        react_mm_re="",
                        react_mm_im="",
                        rms_mm="",
                        tip_nm_re="",
                        tip_nm_im="",
                        tip_rms_nm="",
                    )
                yield row
            print(target, "sheet" if sheet else "rod", x, flush=True)
    if profiles:
        write("current", profiles)


def metal():
    if A != METAL:
        raise ValueError("mismatched wire radii")
    for x in (0.36, PROBE, 0.51):
        f = frequency(x)
        z = copper(f)
        for t in (1, 0.06, 0.03):
            impedance, bound = (z, 0) if t == 1 else clad(f, t)
            check = numerical(f, t, MAGNETIC)
            line = impedance / (2 * pi * A)
            yield dict(
                x=x,
                MHz=f / 1e6,
                thickness_fraction=t,
                copper_skin_um=1e6 / (SIGMA * planar(f).real),
                R_ohm_per_m=line.real,
                X_ohm_per_m=line.imag,
                planar_change=abs(z / planar(f) - 1),
                ccs_change=abs(impedance / z - 1),
                any_passive_core_bound=bound,
                radial_error=abs(check / impedance - 1),
            )
    for f, loss in ((400e6, 7.0), (700e6, 9.7), (900e6, 11.1)):
        print(f / 1e6, "MHz cable loss as R / Cu", cable(f, loss))


def inputs():
    for x in sorted([i / 100 for i in range(36, 52)] + [PROBE]):
        f = frequency(x)
        side = copper(f) / (2 * pi * A)
        cap = planar(f) / (2 * pi * A)
        eps = debye(f)
        yield dict(
            x=x,
            MHz=f / 1e6,
            R_ohm_per_m=side.real,
            X_ohm_per_m=side.imag,
            planar_R_ohm_per_m=cap.real,
            epsilon_real=eps.real,
            loss=-eps.imag / eps.real,
        )


def crossings():
    """Check interpolated crossings on a finer mesh, plus two marker abscissas."""
    from ..delta.curves import Curve, admittance, read

    data = read(HERE / "sweep.csv")
    for sheet in (True, False):
        model = Antenna(not sheet, degree=3, scale=1.25)
        for name in BASE:
            if (name == "sheet") != sheet:
                continue
            curve = Curve({float(r["x"]): admittance(r) for r in data if r["case"] == name})
            xs = [curve.crossing()]
            if name == "both":
                xs.extend([0.42923, 0.44825])
            for x in xs:
                y = 1000 * model.solve(x, *cases(frequency(x))[name]).y
                yield dict(case=name, x=x, G_mS=y.real, B_mS=y.imag)
    # Transfer the entire NPL broad-band example to the probe as a
    # conservative scale test. Keep conductor and loss tangent zero.
    y = 1000 * model.solve(PROBE, 2.3 - 0.006).y
    yield dict(case="wide_drop", x=PROBE, G_mS=y.real, B_mS=y.imag)


def write(label, rows):
    with (HERE / (label + ".csv")).open("w", newline="") as stream:
        for i, row in enumerate(rows):
            if not i:
                out = csv.DictWriter(stream, list(row), lineterminator="\n")
                out.writeheader()
            out.writerow(row)
            stream.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "tables", choices=["metal", "sweep", "probes", "refined", "crossings"], nargs="+"
    )
    for table in parser.parse_args().tables:
        if table == "sweep":
            write("inputs", inputs())
        if table == "crossings":
            write(table, crossings())
        elif table == "metal":
            write(table, metal())
        else:
            write(table, sweep(table))
