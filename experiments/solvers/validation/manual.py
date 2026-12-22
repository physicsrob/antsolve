"""Run the present solver or a historical control on the same 235 free-field probes and 33 translated loops as Fortran."""

from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import hashlib
import json
from multiprocessing import get_context
from pathlib import Path
import sys

import numpy as np
import torch

from compatibility.validation import capture, native, protocol, score
import antsolve
from experiments.integration.study import LineControl


def inputs():
    trials = list(protocol.trials())
    decks = {t: native.deck(t) for t in trials}
    moved = {t: native.translated_loop(d) for t, d in decks.items() if t.family == "loop"}
    info = json.loads((score.HERE / "evidence" / "nec2d.json").read_text())
    for label, group in (("ordered", decks), ("translated", moved)):
        if hashlib.sha256(b"".join(group.values())).hexdigest() != info[label + "_decks_sha256"]:
            raise ValueError(f"{label} inputs differ from the Fortran experiment")
    return {t: (d, moved.get(t)) for t, d in decks.items()}


def measure(t, decks, solver=LineControl()):
    deck, moved = decks
    (result,) = solver.simulate(deck).results
    solution = result.solution
    if (
        result.solver != solver.name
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
        (other,) = solver.simulate(moved).results
        (z,) = other.impedances
        row.update(moved_R_ohm=z.real, moved_X_ohm=z.imag)
    if t.needs_gain:
        row.update(accepted_w=solution.accepted, loss_w=solution.loss)
    if not all(np.isfinite(v) for k, v in row.items() if k != "case"):
        raise ArithmeticError(row)
    return row


def _measurements(cases, jobs, solver):
    if jobs == 1:
        for t, decks in cases.items():
            yield measure(t, decks, solver)
        return

    # Start the long extended-kernel sweeps first. Preserve the protocol order on disk.
    def cost(t):
        return (8 if t.variant == "ek" else 1) * t.segments**2

    with ProcessPoolExecutor(jobs, mp_context=get_context("spawn")) as pool:
        todo = [
            pool.submit(measure, t, cases[t], solver) for t in sorted(cases, key=cost, reverse=True)
        ]
        for task in as_completed(todo):
            yield task.result()


def _identity():
    # The deck hashes are verified separately by inputs() on every run.
    sources = [Path(__file__), *(Path(m.__file__) for m in (capture, native, protocol, score))]
    sources.extend(sorted(Path(antsolve.__file__).parent.rglob("*.py")))
    digest = hashlib.sha256(b"".join(p.read_bytes() for p in sources))
    return [digest.hexdigest(), sys.version, np.__version__, torch.__version__]


def run(folder, jobs=1, *, resume=False, solver=LineControl()):
    """Retain each expensive solve until both tables have passed the scorer."""
    if jobs < 1:
        raise ValueError("jobs must be positive")
    cases = inputs()
    folder.parent.mkdir(parents=True, exist_ok=True)
    pending = folder.with_name(folder.name + ".partial.jsonl")
    identity = [solver.name, *_identity()]
    done = {}
    if resume:
        with pending.open() as f:
            if json.loads(next(f)) != identity:
                raise ValueError("solver, checks or interpreter changed since interruption")
            for line in f:
                row = json.loads(line)
                if row["case"] in done:
                    raise ValueError("duplicate result")
                done[row["case"]] = row
        if done.keys() - {t.name for t in cases}:
            raise ValueError("unexpected result")
    remaining = {t: d for t, d in cases.items() if t.name not in done}
    with pending.open("a" if resume else "x") as f:
        if not resume:
            print(json.dumps(identity), file=f, flush=True)
        for row in _measurements(remaining, jobs, solver):
            print(json.dumps(row, allow_nan=False), file=f, flush=True)
            done[row["case"]] = row
            if len(done) % 10 == 0:
                print(f"{len(done)}/{len(cases)} probes", file=sys.stderr, flush=True)
    save([done[t.name] for t in cases], folder)
    pending.unlink()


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
    parser.add_argument("--resume", action="store_true", help="continue a matching partial run")
    parser.add_argument(
        "--default", action="store_true", help="use the shipping solver instead of the line control"
    )
    args = parser.parse_args()
    if args.directory.exists():
        parser.error("choose a new output directory")
    solver = antsolve.DefaultSolver() if args.default else LineControl()
    run(args.directory, args.jobs, resume=args.resume, solver=solver)
