"""Reverse the beam of a two-element array using a saved structure."""

from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from antsolve import DefaultSolver, NEC2

# Two vertical dipoles, a quarter wavelength apart along x.
ARRAY = """CE Phased pair at 299.8 MHz
GW 1 15 -0.125 0 -0.235 -0.125 0 0.235 0.001
GW 2 15  0.125 0 -0.235  0.125 0 0.235 0.001
GE
FR 0 1 0 0 299.8
"""


def gains(solver, saved, sign):
    # The first element gets 1 V. The second gets +j or -j V.
    drive = f"""CE Change the second feed phase
GF
GE
EX 0 1 8 0 1
EX 0 2 8 0 0 {sign}
RP 0 1 2 1000 90 0 0 180
EN
"""
    (result,) = solver.simulate(drive, green=saved).results
    return result.observations[0].pattern.total_db


def main():
    print("Solver     Phase (deg)    +x (dBi)    -x (dBi)")
    with TemporaryDirectory() as directory:
        for solver in (NEC2(), DefaultSolver()):
            # WG prepares the antenna without a drive. Each method has its own file.
            run = solver.simulate(ARRAY + "WG\nEN\n")
            path = Path(directory) / f"{solver.name}.bin"
            path.write_bytes(run.saves[0].file.to_bytes())
            saved = solver.read_green(path.read_bytes())

            lead = gains(solver, saved, +1)
            lag = gains(solver, saved, -1)
            for phase, (plus_x, minus_x) in ((90, lead), (-90, lag)):
                print(f"{solver.name:9} {phase:+11} {plus_x:11.2f} {minus_x:11.2f}")
            # Reflection swaps the elements, so opposite phase shifts swap the gains.
            np.testing.assert_allclose(lead, lag[::-1], rtol=0, atol=1e-6)


if __name__ == "__main__":
    main()
