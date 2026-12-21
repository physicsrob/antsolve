"""Replay the wall differences and resolve the contributions to each slope."""

from argparse import ArgumentParser
from cmath import isclose, isfinite
from csv import DictReader
from dataclasses import dataclass
from itertools import combinations_with_replacement
from math import sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
RUNS = (("guide", "low"), ("guide", "high"), ("wire", "low"), ("wall6", "low"))


@dataclass(frozen=True)
class Slope:
    z: complex = 0j
    p: float = 0.0

    def __add__(self, other):
        return Slope(self.z + other.z, self.p + other.p)

    def __sub__(self, other):
        return Slope(self.z - other.z, self.p - other.p)

    def show(self):
        return f"{self.z:.9f} ohm  {1e9 * self.p:+.7f} nW"

    def relative(self, reference):
        return f"|ΔZ| {abs(self.z / reference.z - 1):.6%}, ΔP {self.p / reference.p - 1:+.6%}"


def rows(folder, grid, rule=None):
    if grid == "wall6":
        yield from (record for record in rows(folder, "guide", rule) if not record[0])
    path = folder / (f"{grid}-{rule}.csv" if rule else f"{grid}.csv")
    with path.open(newline="") as stream:
        for row in DictReader(stream):
            wall = int(row["wall"])
            if row["grid"] != grid or row.get("rule") != rule or wall not in (0, 1):
                raise ValueError(f"unexpected measurement {row}")
            z = complex(float(row["Z_re"]), float(row["Z_im"]))
            dz = complex(float(row["dZ_re"]), float(row["dZ_im"]))
            p = float(row["dP_W"])
            if not all(map(isfinite, (z, dz, p))) or z.real <= 0:
                raise ValueError(f"invalid measurement {row}")
            yield wall, z, Slope(dz, p), row


def check_term(z, term, bound):
    # |integral Ea.Eb| <= ||Ea|| ||Eb|| with I = 1/Z. Cross terms occur twice.
    if bound < 0 or max(abs(term.z) / (2 * abs(z) ** 2), abs(term.p)) > bound * (1 + 1e-10):
        raise ValueError(f"reaction exceeds energy {term}")


def pair(folder, grid, rule):
    z, ad = {}, {}
    for w, bare, term, row in rows(folder, grid):
        if w in z or not 0 <= float(row["residual"]) < 1e-8:
            raise ValueError("duplicate or unresolved site solve")
        z[w], ad[w] = bare, term
        check_term(bare, term, term.p)
    if set(z) != {0, 1}:
        raise ValueError("expected both wall configurations")
    terms = ({}, {})
    for w, bare, term, row in rows(folder, grid, rule):
        key = row["first"], row["second"]
        if not isclose(bare, z[w], rel_tol=1e-9) or key in terms[w]:
            raise ValueError("duplicate field or mismatch with the air solution")
        terms[w][key] = term
    for w, fields in enumerate(terms):
        components = ("metal", "wall", "soil") if w else ("metal", "soil")
        if set(fields) != set(combinations_with_replacement(components, 2)):
            raise ValueError("missing or duplicate field products")
        for (a, b), value in fields.items():
            bound = value.p if a == b else 2 * sqrt(fields[a, a].p * fields[b, b].p)
            check_term(z[w], value, bound)
        full = sum(fields.values(), Slope())
        check_term(z[w], full, full.p)
    changes = {key: value - terms[0].get(key, Slope()) for key, value in terms[1].items()}
    direct = changes.pop(("metal", "metal"))
    external = sum(changes.values(), Slope())
    return ad[1] - ad[0], direct, external, changes


def main(folder):
    controls = {}
    for grid, rule in RUNS:
        ad, metal, external, changes = pair(folder, grid, rule)
        total = metal + external
        controls[grid, rule] = total, external
        print(grid, rule)
        for label, value in (("full", total), ("metal", metal), ("external", external), ("AD", ad)):
            print(f"  {label:8} {value.show()}")
        print(f"  AD relative to full  {ad.relative(total)}")
        print(f"  AD relative to metal {ad.relative(metal)}")
        for names, value in changes.items():
            print(f"  {' x '.join(names):14} {value.show()}")
        reflected = sum((v for names, v in changes.items() if "soil" in names), Slope())
        print(f"  all soil terms {reflected.show()}")
    full, external = controls.pop(("guide", "low"))
    print("Changes relative to guide low")
    for (grid, rule), (f, ext) in controls.items():
        print(f"  {grid} {rule} full {f.relative(full)}, external {ext.relative(external)}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--folder", type=Path, default=HERE)
    main(parser.parse_args().folder)
