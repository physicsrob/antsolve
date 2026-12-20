"""Use the original Fig. 6 calibration to measure all visible hybrid symbols."""

from csv import DictWriter
from pathlib import Path
import sys

import numpy as np

from ...physics.figure6 import digitize


def symbols(data):
    for name, panel in (("R", digitize.R), ("X", digitize.X)):
        runs = [digitize.centers(data, panel, threshold) for threshold in (35, 95, 155)]
        for index, (x, y) in sorted(runs[1].items()):
            shift = np.max(abs(np.array([r[index] for r in runs]) - [x, y]))
            yield dict(
                n=index,
                part=name,
                plotted_mhz=f"{panel.mhz(x):.3f}",
                loaded_ohm=f"{panel.ohm(y):.2f}",
                threshold_shift_px=f"{shift:.3f}",
            )


if __name__ == "__main__":
    rows = list(symbols(digitize.raster(Path(sys.argv[1]))))
    out = DictWriter(sys.stdout, list(rows[0]), lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
