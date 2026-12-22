"""Compare the two short TN 688 Yagis. No assumption about a 50-ohm match."""

import argparse
import csv
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[3]
CASES = {
    # Fold length and vertical separation in wavelengths, numerical subdivision
    "original": (0.50, 0.025, 1),
    "refined": (0.50, 0.025, 2),
    "closer": (0.50, 0.015, 1),
    "wider": (0.50, 0.040, 1),
    "shorter": (0.47, 0.025, 1),
}


def model(count, length, gap):
    """Keep the parasitic elements as tabulated. Change only the folded driver."""
    name = f"yagi_{count:02}.nec"
    lines = (ROOT / "benchmarks/nbs/free" / name).read_text().splitlines()
    if (length, gap) != CASES["original"][:2]:
        # Original arms span 0.5 wavelength, centered at a height of 3 wavelengths.
        wave = 4 * abs(float(lines[2].split()[4]))
        for i in range(2, 6):
            card = lines[i].split()
            if card[:2] != ["GW", str(i - 1)]:
                raise ValueError("unexpected folded driver")
            for j in (4, 7):
                y = (1 if float(card[j]) > 0 else -1) * wave * length / 2
                card[j] = f"{y:.9f}"
                sign = 1 if float(card[j + 1]) > 3 * wave else -1
                card[j + 1] = f"{wave * (3 + sign * gap / 2):.9f}"
            lines[i] = " ".join(card)
    if not lines[-2].startswith("RP "):
        raise ValueError("missing power pattern")
    lines[-2] = "RP 0 1 2 0 90 0 0 180"
    return "\n".join(lines) + "\n"


def run(smoke):
    import numpy as np
    import torch
    from antsolve import DefaultSolver

    torch.set_num_threads(1)
    solver = DefaultSolver()
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow("case elements forward_dBi back_dBi front_back_db".split())
    for name, (length, gap, parts) in CASES.items():
        for n in (3, 5):
            deck = model(n, length, gap)
            (result,) = solver.simulate(deck, subdivisions=parts).results
            (obs,) = result.observations
            np.testing.assert_array_equal(obs.points, [[90, 0], [90, 180]])
            if result.frequency_mhz != 400 or obs.grid.directive:
                raise ValueError("expected 400 MHz total power gain")
            forward, back = obs.pattern.total_db
            out.writerow([name, n, forward, back, forward - back])
            sys.stdout.flush()
        if smoke:
            break


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--smoke", action="store_true")
    args = parser.parse_args()
    run(args.smoke)
