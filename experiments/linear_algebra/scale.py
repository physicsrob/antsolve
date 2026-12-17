"""Scaling at fixed segment length. Use separate processes per case for peak RSS."""

import csv
import json
import resource
import subprocess
import sys
import time

from ..reference.models import RESULTS, F, Model, Wire


def rods(n, ground=-1):
    # Parallel isolated rods, 32 equal segments per rod (one shorter case).
    # Even center pair: excite the lower indexed segment of the middle rod.
    per = min(n, 32)
    if n % per:
        raise ValueError(n)
    count = n // per
    wires = tuple(
        Wire(1 + i, per, (-0.25, i * 0.06, 0.3), (0.25, i * 0.06, 0.3)) for i in range(count)
    )
    return Model(wires, ((1 + count // 2, per // 2, 1.0),), F, ground)


def sample(m, p, pattern):
    from ..reference.engine import run

    p.start(False)
    out, t = run(p.api, m, pattern)
    return dict(
        total=sum(t.values()),
        **t,
        **p.profile(),
        R=out["impedance"][0].real,
        X=out["impedance"][0].imag,
    )


def isolated(n, ground, pattern):
    from ..reference.probe import Probe

    p = Probe()
    m = rods(n, ground)
    # First use (includes library initialization) and steady-state trials.
    trials = 7 if n <= 256 else 5 if n <= 1024 else 3 if n <= 2048 else 2
    rows = []
    for i in range(trials):
        row = sample(m, p, pattern)
        row.update(peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)
        rows.append(dict(n=n, gn=ground, with_pattern=pattern, trial=i, **row))
    return rows


if __name__ == "__main__":
    if len(sys.argv) > 1:
        print(json.dumps(isolated(int(sys.argv[1]), int(sys.argv[2]), bool(int(sys.argv[3])))))
    else:
        with open(RESULTS / "scale.csv", "w") as out:
            writer = None
            for n in (16, 32, 64, 128, 256, 512, 1024, 2048, 4096):
                for g in (-1, 1, 2):
                    for pattern in (0, 1):
                        if (g == 1 and pattern) or (n > 1024 and pattern) or (n > 2048 and g == 1):
                            continue
                        t = time.perf_counter()
                        rows = json.loads(
                            subprocess.check_output(
                                [sys.executable, "-m", __spec__.name, str(n), str(g), str(pattern)]
                            )
                        )
                        if writer is None:
                            writer = csv.DictWriter(out, rows[0].keys())
                            writer.writeheader()
                        writer.writerows(rows)
                        out.flush()
                        print(n, g, pattern, round(time.perf_counter() - t, 3), flush=True)
