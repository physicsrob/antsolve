"""Forward-mode wall and clearance check with a separate static-limit projection."""

import csv
from pathlib import Path
import sys
from unittest.mock import patch

import torch
from antsolve.solvers.joint import solid
from ...assembly.records import complex_columns
from ...field import panel
from ...field.earth import EARTH
from .place import projection


def measure(ground):
    system = panel.GRIDS["center8"].system(ground=ground)
    bare = system.without_solid().solve().impedance.item()
    loaded, dy = panel.derivative(system, panel.EPS, translate=True)
    return {
        "case": "soil" if ground else "air",
        "unknowns": system.unknowns,
        **complex_columns("air_Z", bare),
        **complex_columns("dZ", loaded.impedance.item() - bare),
        **complex_columns("dy_Z", dy),
        "heat_W": loaded.absorbed_power().item(),
        "feed_W": loaded.accepted_power.item(),
        "outgoing_W": loaded.power_split(order=10).total.item()
        if ground
        else loaded.radiated_power(order=10).item(),
    }


if __name__ == "__main__":
    torch.set_num_threads(1)
    with patch.object(solid, "matrix", projection), Path(sys.argv[1]).open("x", newline="") as f:
        for medium in (None, EARTH):
            row = measure(medium)
            if medium is None:
                writer = csv.DictWriter(f, list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            f.flush()
            print(row, flush=True)
