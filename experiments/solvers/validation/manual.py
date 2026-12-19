"""Run Galerkin on the same 235 free-field probes and 33 translated loops as Fortran."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import hashlib
import json
from multiprocessing import get_context
from pathlib import Path
import sys

import numpy as np

from compatibility.validation import capture, native, protocol, score
from necneo import Galerkin


def inputs():
    trials = list(protocol.trials())
    decks = {t: native.deck(t) for t in trials}
    moved = {t: native.translated_loop(d) for t, d in decks.items() if t.family == "loop"}
    info = json.loads((score.HERE / "evidence" / "nec2d.json").read_text())
    for label, group in (("ordered", decks), ("translated", moved)):
        if hashlib.sha256(b"".join(group.values())).hexdigest() != info[label + "_decks_sha256"]:
            raise ValueError(f"{label} inputs differ from the Fortran experiment")
    return {t: (d, moved.get(t)) for t, d in decks.items()}


def measure(t, decks):
    deck, moved = decks
    (result,) = Galerkin().simulate(deck).results
    solution = result.solution
    if (
        result.solver != "galerkin"
        or len(solution.currents) != t.segments
        or not np.isclose(result.frequency_mhz, t.mhz, rtol=1e-9, atol=0)
    ):
        raise ValueError(t.name)
    gain = None
    if t.needs_gain:
        (observation,) = result.observations
        gain = observation.pattern.total_db.reshape(-1)
        axis = np.arange(361) * 0.5
        cut = (axis, np.zeros_like(axis)) if t.family == "feed" else (np.full_like(axis, 90), axis)
        np.testing.assert_array_equal(observation.points, np.column_stack(cut))
    row = capture.observation(t, result.impedances, solution.currents, gain)
    if moved is not None:
        (other,) = Galerkin().simulate(moved).results
        (z,) = other.impedances
        row.update(moved_R_ohm=z.real, moved_X_ohm=z.imag)
    if t.needs_gain:
        row.update(accepted_w=solution.accepted, loss_w=solution.loss)
    if not all(np.isfinite(v) for k, v in row.items() if k != "case"):
        raise ArithmeticError(row)
    return row


def run(jobs):
    cases = inputs()
    if jobs == 1:
        return [measure(t, decks) for t, decks in cases.items()]

    # Start the long extended-kernel sweeps first. Preserve the protocol order on disk.
    def cost(t):
        return (8 if t.variant == "ek" else 1) * t.segments**2

    results = {}
    with ProcessPoolExecutor(jobs, mp_context=get_context("spawn")) as pool:
        todo = {pool.submit(measure, t, cases[t]): t for t in sorted(cases, key=cost, reverse=True)}
        for i, task in enumerate(as_completed(todo), 1):
            results[todo[task]] = task.result()
            if i % 10 == 0:
                print(f"{i}/{len(todo)} probes", file=sys.stderr, flush=True)
    return [results[t] for t in cases]


def save(rows, folder):
    folder.mkdir(exist_ok=False, parents=True)
    special = ("moved_R_ohm", "moved_X_ohm", "accepted_w", "loss_w")
    with (folder / "manual.csv").open("x") as f, (folder / "manual-controls.csv").open("x") as g:
        main = csv.DictWriter(f, score.COLUMNS, lineterminator="\n")
        controls = csv.DictWriter(g, ("case", *special), lineterminator="\n")
        main.writeheader()
        controls.writeheader()
        for row in rows:
            main.writerow({k: v for k, v in row.items() if k not in special})
            extra = {k: row[k] for k in special if k in row}
            if extra:
                controls.writerow(dict(case=row["case"], **extra))
    score.score(score.read_rows(folder / "manual.csv"))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="a new output directory")
    parser.add_argument("--jobs", type=int, default=1, help="use one BLAS thread per worker")
    args = parser.parse_args()
    if args.directory.exists():
        parser.error("choose a new output directory")
    save(run(args.jobs), args.directory)
