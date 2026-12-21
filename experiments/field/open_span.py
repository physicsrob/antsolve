"""Independent current basis for an uncapped 500 mm tube with a 2 mm voltage span."""

from pathlib import Path

import numpy as np

from ..assembly.wirecheck.tables import columns, save
from ..galerkin import reference


def study():
    k = reference.electrical_length(285e6)
    # Retain the earlier global open-rim basis. Only the source and the
    # receiving voltage functional change with the span.
    high = reference.high_integral(k, 1024, reference.CUTOFF, reference.PANEL_ORDER)
    matrix = reference.operator(k, high, reference.BRANCH_ORDER)
    for width in (0.5 / 21, 0.002):
        for n in (256, 512, 1024):
            drive = reference.excitation(n, fraction=width / 0.5)
            solution = np.linalg.solve(matrix[:n, :n], drive)
            z = 1 / (drive @ solution)
            print(width, n, z, flush=True)
            yield dict(span_m=width, modes=n, **columns(Z=z))


if __name__ == "__main__":
    save(Path(__file__).with_name("insulated") / "span.csv", list(study()))
