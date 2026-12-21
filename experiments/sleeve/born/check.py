"""Check and sum the air-limit slopes. Requires only Python for saved data."""

from argparse import ArgumentParser
from cmath import isclose, isfinite
from csv import DictReader
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
CASES = ("coarse", "axial", "angular", "quadrature")
REGIONS = ("arms", "top", "legs", "bottom", "drive")
AXES = ("radial", "hoop", "axial")


def values(row):
    z = complex(float(row["Z_re"]), float(row["Z_im"]))
    dz = complex(float(row["dZ_re"]), float(row["dZ_im"]))
    dp = float(row["dP_W"])
    if not all(map(isfinite, (z, dz, dp))) or dp <= 0:
        raise ValueError(f"invalid measurement {row}")
    # |integral E.E| <= integral |E|^2 with peak V=1, I=1/Z.
    if abs(dz) > 2 * abs(z) ** 2 * dp * (1 + 1e-12):
        raise ValueError(f"reaction exceeds energy for {row}")
    return z, dz, dp


def read(path):
    z, slopes = {}, {}
    with path.open(newline="") as file:
        for row in DictReader(file):
            case = row["case"]
            key = case, row["region"], row["component"]
            bare, dz, dp = values(row)
            if key in slopes or bare != z.setdefault(case, bare):
                raise ValueError(f"duplicate or inconsistent row {key}")
            slopes[key] = dz, dp
    if set(slopes) != set(product(CASES, REGIONS, (*AXES, "line"))):
        raise ValueError("expected all fields on four grids")
    if not isclose(z["axial"], z["quadrature"], rel_tol=1e-10):
        raise ValueError("the quadrature check requires matching bare solutions")
    return z, slopes


def total(slopes, case, regions=REGIONS, axes=AXES):
    pairs = (slopes[case, region, axis] for region, axis in product(regions, axes))
    return tuple(map(sum, zip(*pairs, strict=True)))


def compare(path, z, slopes):
    print("Jacket       dZ (ohm)                dP (uW)      |dZ error| %   dP bias %")
    seen = set()
    with path.open(newline="") as file:
        for row in DictReader(file):
            case = row["case"]
            bare, dz, dp = values(row)
            if case not in CASES[:-1] or case in seen:
                raise ValueError(f"unexpected jacket grid {case}")
            seen.add(case)
            if float(row["P_W"]) != 0 or not isclose(bare, z[case], rel_tol=1e-8):
                raise ValueError(f"jacket did not recover air for {case}")
            reference = "quadrature" if case == "axial" else case
            rz, rp = total(slopes, reference)
            print(
                f"{case:10} {dz:.7f}   {1e6 * dp:.8f}   "
                f"{100 * abs(dz / rz - 1):.6f}   {100 * (dp / rp - 1):+.6f}"
            )
    if not {"coarse", "axial"} <= seen:
        raise ValueError("missing jacket comparison on a requested grid")


def summary(folder):
    z, slopes = read(folder / "fields.csv")
    print("Grid           Z (ohm)                   dZ (ohm)                  dP (uW)")
    for case in CASES:
        dz, dp = total(slopes, case)
        print(f"{case:12} {z[case]:.8f}   {dz:.8f}   {1e6 * dp:.8f}")
    print("Region       dZ (ohm)                 dP (uW)    axial %      line bias %")
    for region in (*REGIONS, "all"):
        where = REGIONS if region == "all" else (region,)
        dz, dp = total(slopes, "quadrature", where)
        _, axial = total(slopes, "quadrature", where, ("axial",))
        _, line = total(slopes, "quadrature", where, ("line",))
        print(
            f"{region:10} {dz:.7f}   {1e6 * dp:.8f}   "
            f"{100 * axial / dp:.6f}   {100 * (line / dp - 1):+.6f}"
        )

    compare(folder / "jacket.csv", z, slopes)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--folder", type=Path, default=HERE)
    summary(cli.parse_args().folder)
