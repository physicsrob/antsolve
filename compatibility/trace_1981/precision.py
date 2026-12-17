"""Compare CPU solve precision on pinned, already assembled 1981 wire systems."""

import argparse
import csv
from pathlib import Path
import sys

import torch

from ..intermediates.stages import native, relative
from ..printed_candidate import rows
from ..program import parse_program
from .replay import array_hash, examples


def solve(matrix, rhs):
    a = torch.from_numpy(matrix)
    b = torch.from_numpy(rhs[:, None])
    yield "double", torch.linalg.solve(a, b)
    lu, pivots = torch.linalg.lu_factor(a.cfloat())

    def correction(r):
        return torch.linalg.lu_solve(lu, pivots, r.cfloat()).cdouble()

    x = correction(b)
    yield "single", x
    yield "mixed", x + correction(b - a @ x)


def printed(z):
    return f"{z.real:.5E}", f"{z.imag:.5E}"


def measure(root):
    pins = {r["name"]: r for r in rows("trace_1981/runs.tsv") if r["program"] == "nec"}
    for case, pin, _ in examples():
        folder = root / case.name / "nec"
        trace = folder / ("aligned" if pin["storage"] == "disk" else "trace")
        if array_hash(trace) != pins[case.name]["aligned_units"]:
            raise ValueError(f"unexpected native arrays for {case.name}")
        (event,) = parse_program(case.data, "fixed-bz").executions
        ref = native(trace, event, event.model.f)
        feed = event.feeds[0][1] - 1
        voltage = event.model.sources[0][2]
        ref.verify(feed, voltage)
        basis = ref.current_basis[0] + ref.current_basis[2]
        for mode, solution in solve(ref.matrix, ref.rhs):
            x = solution[:, 0].numpy()
            current = ref.geometry.wavelength * (basis @ x)
            z = voltage / current[feed]
            yield (
                case.name,
                mode,
                f"{relative(x - ref.x, ref.x):.9g}",
                f"{abs(z - ref.z) / abs(ref.z):.9g}",
                f"{abs(z - ref.z):.9g}",
                *printed(ref.z),
                *printed(z),
                int(printed(z) == printed(ref.z)),
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("trace", type=Path, help="output from compatibility.trace_1981.replay")
    args = parser.parse_args()
    torch.set_num_threads(1)
    writer = csv.writer(sys.stdout, delimiter="\t", lineterminator="\n")
    writer.writerow(
        "name mode x_rel Z_rel abs_dZ_ohm nec_R nec_X torch_R torch_X printed_match".split()
    )
    writer.writerows(measure(args.trace))
