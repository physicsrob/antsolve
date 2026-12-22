"""One record per calculation for comparing two local builds on the same machine.

Run with python -m experiments.solvers.snapshot and redirect stdout to a new file.
These byte digests help locate changes. Use the acceptance criteria for pass/fail.
"""

from dataclasses import fields, is_dataclass
from hashlib import sha256
from io import BytesIO
import json

import numpy as np

import antsolve
from . import Galerkin, NEC2, coverage, replay


def cases():
    for suite, dialect, name, data in replay.decks():
        yield "replay", coverage.Case(suite + "/" + name, data, dialect), 1
    for case in coverage.cases():
        yield "coverage", case, 1
        for count in coverage.refinements(case):
            yield "refined", case, count


def arrays(key, item):
    """Keep full-precision measurements in field order. Hash the actual save files separately."""
    if is_dataclass(item):
        for field in fields(item):
            if field.name not in {"fill_seconds", "factor_seconds", "execution", "file"}:
                yield from arrays(f"{key}/{field.name}", getattr(item, field.name))
        if isinstance(item, antsolve.Result):
            yield from arrays(f"{key}/impedances", item.impedances)
    elif isinstance(item, tuple):
        for index, child in enumerate(item):
            yield from arrays(f"{key}/{index}", child)
    elif item is not None:
        array = np.asarray(item)
        if array.dtype.hasobject:
            raise TypeError(f"cannot snapshot object data in {key}")
        yield key, array


def record(method, case, parts):
    try:
        run = method.simulate(case.data, dialect=case.dialect, subdivisions=parts)
    except antsolve.Unsupported as error:
        return {"refused": error.reason}
    stream = BytesIO()
    np.savez(stream, **dict(arrays("actions", run.actions)))
    return {
        "report": sha256("\n".join(replay._untimed(run.listing)).encode()).hexdigest(),
        "files": {name: sha256(data).hexdigest() for name, data in run.artifacts.items()},
        "saved": [sha256(save.file.to_bytes()).hexdigest() for save in run.saves],
        "measurements": sha256(stream.getbuffer()).hexdigest(),
        "actions": len(run.actions),
    }


def records():
    for suite, case, parts in cases():
        # Only the original intervals go through the native historical path.
        methods = (replay._SharedNEC2(), Galerkin())
        if parts == 1:
            methods = (NEC2(), *methods)
        for method in methods:
            key = (suite, case.dialect, case.name, parts, type(method).__name__)
            yield {"case": key, **record(method, case, parts)}


if __name__ == "__main__":
    for entry in records():
        print(json.dumps(entry, sort_keys=True), flush=True)
