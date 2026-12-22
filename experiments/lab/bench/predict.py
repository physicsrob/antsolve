"""Compute the preregistered predictions from public Antsolve interfaces."""

import argparse
import csv
from pathlib import Path

import torch

from .model import STATIONS, TRIALS, solve


def run(filename, trials):
    if filename.exists():
        with filename.open(newline="") as stream:
            rows = list(csv.DictReader(stream))
        done = {(r["trial"], float(r["beta_h"])) for r in rows}
    else:
        filename.parent.mkdir(parents=True, exist_ok=True)
        done = set()
    for label in trials:
        for phase in STATIONS:
            if (label, phase) in done:
                continue
            row = dict(trial=label, beta_h=phase, **solve(phase, TRIALS[label]))
            with filename.open("a", newline="") as stream:
                writer = csv.DictWriter(stream, row.keys(), lineterminator="\n")
                if not done:
                    writer.writeheader()
                writer.writerow(row)
            done.add((label, phase))
            print(label, phase, "rad", row["panels"], "panels", flush=True)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("output", type=Path, help="CSV checkpoint, resumes missing rows")
    cli.add_argument("--trial", choices=TRIALS, action="append")
    args = cli.parse_args()
    torch.set_num_threads(1)
    run(args.output, args.trial or TRIALS)
