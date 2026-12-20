"""Replay the stored bond comparisons using only the Python standard library."""

from argparse import ArgumentParser
import csv
import json
from pathlib import Path

ROOT = Path(__file__).parent
CASES = ("bonded", "lifted", "rings", "foot", "rings12", "rings24")
PORTS = range(3)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def reference():
    with (ROOT / "../../physics/bond/exchange.csv").open() as f:
        row = next(r for r in csv.DictReader(f) if r["case"] == "bonded12")
    return (
        complex(float(row["raised_G_mS"]), float(row["raised_B_mS"])) / 1000,
        complex(float(row["raised_rim_real_mA"]), float(row["raised_rim_imag_mA"])) / 1000,
        *(
            complex(float(row[f"raised_R{i}_ohm"]), float(row[f"raised_X{i}_ohm"]))
            for i in (12, 21)
        ),
    )


def vector(raw):
    return [complex(*z) for z in raw]


def matrix(entry):
    return [[entry(i, j) for j in PORTS] for i in PORTS]


def positive(a, label):
    """Positive real Schur pivots imply positive definite Hermitian form."""
    while a:
        p = a[0][0]
        require(p.real > 0 and abs(p.imag) < 1e-13, label)
        a = [
            [z - row[0] * w / p.real for z, w in zip(row[1:], a[0][1:], strict=True)]
            for row in a[1:]
        ]


def power(row, y):
    g = matrix(lambda i, j: (y[i][j] + y[j][i].conjugate()) / 2)
    positive(g, "nonpositive conductance")
    v = vector(row["weak"])
    minimum = row["minimum_g"]
    require(minimum > 0 and abs(sum(abs(z) ** 2 for z in v) - 1) < 1e-10, "weakest mode scale")
    positive(
        matrix(lambda i, j: g[i][j] - (0.99999 * minimum if i == j else 0)), "lower conductance"
    )
    for i in PORTS:
        require(abs(sum(g[i][j] * v[j] for j in PORTS) - v[i] * minimum) < 1e-13, "eigenvector")

    def test(key):
        r = list(map(vector, row[key]))
        require(
            max(abs(r[i][j] - r[j][i].conjugate()) for i in PORTS for j in PORTS) < 1e-12,
            "non-Hermitian radiation",
        )
        # No inverse or eigensolver needed for the all-drive acceptance test.
        for sign in (-1, 1):
            positive(
                matrix(lambda i, j: 0.001 * g[i][j] + sign * (r[i][j] - g[i][j])), "all-drive power"
            )
        direct = r[3][3].real
        require(abs(direct / minimum - 1) < 0.001, "weakest direct radiation")
        p = sum(v[i].conjugate() * r[i][j] * v[j] for i in PORTS for j in PORTS)
        require(abs(p / direct - 1) < 1e-6, "direct and synthesized radiation")
        return r

    r = test("radiation")
    control = sum(abs(v[i]) ** 2 * r[i][i].real for i in PORTS) / minimum
    require(abs(control - 1) > 0.1, "dropping interference did not expose the weak mixture")
    if row["case"] == "bonded":
        fine = test("radiation_fine")
        for sign in (-1, 1):
            positive(
                matrix(lambda i, j: 0.001 * g[i][j] + sign * (fine[i][j] - r[i][j])),
                "angular control",
            )
    return control


def test(row, label):
    require(row["case"] == label and 0 <= row["residual"] < 1e-8, "case or residual")
    y = list(map(vector, row["admittance"]))
    control = power(row, y)
    for i in PORTS:
        for j in range(i):
            require(abs(y[i][j] - y[j][i]) < 1e-4 * abs(y[i][j]), "nonreciprocal admittance")
    # Third port is the dipole. The second rod drive voltage is held at zero.
    det = y[0][0] * y[2][2] - y[0][2] * y[2][0]
    transfer = -y[0][2] / det
    require(abs(1 - y[2][0] / y[0][2]) < 1e-4, "reverse transfer")
    cuts = {k: vector(v) for k, v in row["cuts"].items()}
    for j in PORTS:
        tol = 1e-6 * max(abs(y[i][j]) for i in PORTS)
        require(abs(cuts["edge_defect"][j]) < tol, "edge mismatch")
        require(abs(cuts["tube"][j] - cuts["roof"][j]) < tol, "rim current")
        require(abs(cuts["cut"][j] - cuts["tube"][j] - cuts["divergence"][j]) < tol, "divergence")
        if label == "lifted":
            require(abs(cuts["free_flux"][j]) < tol and abs(cuts["cut"][j]) < tol, "free rim")

    scale = max(abs(y[i][0]) for i in PORTS)
    loop, displacement = vector(row["loop_5"])
    defect = abs(loop - displacement - cuts["cut"][0]) / scale
    require(defect < 0.001, "Ampere-Maxwell circulation")
    if label == "lifted":
        require(abs(loop) > 0.001 * scale, "omitting the displacement should be detectable")
    if label == "bonded":
        old, flux = vector(row["loop_3"])
        require(max(abs(old - loop), abs(flux - displacement)) / scale < 0.001, "loop integration")
    print(
        f"{label:8} Z12 {transfer:.6f} ohm  loop defect {defect * 1e6:.4g} ppm  "
        f"no interference {control:.1f}x"
    )
    return y[0][0], cuts["tube"][0], transfer, loop


def compare(before, after, label, *, earlier_misses=()):
    errors = [abs(new / old - 1) for new, old in zip(after, before, strict=True)]
    limits = (0.005, 0.005, 0.005, 0.01)
    names = ("admittance", "rim current", "transfer", "circulation")
    missed = [name for name, e, t in zip(names, errors, limits, strict=True) if e >= t]
    print(f"{label}  " + ", ".join(f"{n} {v:.4%}" for n, v in zip(names, errors, strict=True)))
    if missed:
        print("  Outside the mesh budget for " + ", ".join(missed))
        require(set(missed) <= set(earlier_misses), "joint refinement")


def check(root, require_initial=False):
    rows = {name: test(json.loads((root / (name + ".json")).read_text()), name) for name in CASES}
    base, lifted = rows["bonded"], rows["lifted"]
    y, i, z12, z21 = reference()
    for result, prior in zip((*base[:3], base[2]), (y, i, z12, z21), strict=True):
        require(abs(result / prior - 1) < 0.01, "independent ordered-pair reference")
    for name, row in rows.items():
        if name != "lifted":
            require(abs(base[2] - lifted[2]) > abs(base[2] - row[2]), "lift versus mesh")
    require(abs(lifted[2] / base[2] - 1) > 0.01, "lift signal")
    compare(base, rows["foot"], "Two to four axial intervals")
    compare(
        base,
        rows["rings"],
        "Three to six rings",
        earlier_misses=() if require_initial else ("admittance", "rim current", "circulation"),
    )
    compare(
        rows["rings"],
        rows["rings12"],
        "Six to twelve rings",
        earlier_misses=("admittance", "rim current"),
    )
    compare(rows["rings12"], rows["rings24"], "Twelve to twenty-four rings")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", nargs="?", type=Path, default=ROOT)
    parser.add_argument(
        "--require-initial",
        action="store_true",
        help="require the starting three-ring mesh to meet the refinement budget",
    )
    args = parser.parse_args()
    check(args.directory, args.require_initial)
