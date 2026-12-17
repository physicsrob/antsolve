"""Compare already frozen decisions, using the score on each mesh's own baseline."""

import argparse
import csv
from itertools import pairwise
import math
from statistics import mean
import sys

from .rebuild import EVIDENCE, MESHES, frequencies, training
from .station import BANDS


def direction(a, b):
    if abs(b - a) <= 1e-10 * max(1.0, abs(a), abs(b)):
        return 0
    return 1 if b > a else -1


def rows(filename):
    with (EVIDENCE / filename).open(newline="") as f:
        return list(csv.DictReader(f))


def on_mesh(data, k, parts, name=None):
    return [
        r
        for r in data
        if int(r["factor"]) == k
        and int(r["drive_parts"]) == parts
        and (name is None or r["problem"] == name)
    ]


def comparisons():
    evaluations = rows("transfer.csv")
    slopes = rows("derivatives.csv")
    for name, path in training():
        (chosen,) = (t for t in path if t.selected)
        moves = [direction(a.training_score, b.training_score) for a, b in pairwise(path)]
        for k, parts in MESHES:
            series = on_mesh(evaluations, k, parts, name)
            if [(int(r["step"]), float(r["MHz"])) for r in series] != [
                (t.step, f) for t in path for f in frequencies(name)
            ]:
                raise ValueError(f"incomplete comparison for {name}")
            scores = [float(r["score"]) for r in series[:: len(frequencies(name))]]
            signs = [direction(a, b) for a, b in pairwise(scores)]
            opposite = [
                i for i, (a, b) in enumerate(zip(moves, signs, strict=True), 1) if a * b < 0
            ]
            tied = sum(a * b == 0 for a, b in zip(moves, signs, strict=True))
            best = max(range(len(scores)), key=scores.__getitem__)
            selected = scores[chosen.step]
            predicted = sum(
                float(r["first_move_term"])
                for r in on_mesh(slopes, k, parts, name)
                if int(r["step"]) == 0
            )
            yield dict(
                problem=name,
                factor=k,
                drive_parts=parts,
                segments=int(series[0]["segments"]),
                start=scores[0],
                predicted_first_delta=predicted,
                first_delta=scores[1] - scores[0],
                first_sign=signs[0],
                selected_step=chosen.step,
                selected_score=selected,
                selected_delta=selected - scores[0],
                selected_sign=direction(scores[0], selected),
                best_step=best,
                best_advantage=scores[best] - selected,
                adjacent_nonties=len(signs) - tied,
                reversals=len(opposite),
                reversed_steps=" ".join(map(str, opposite)),
            )


def bands():
    data = rows("station.csv")
    path = dict(training())["doublet"]
    (chosen,) = (t for t in path if t.selected)
    for k, parts in MESHES:
        series = on_mesh(data, k, parts)
        means = []
        for band, _, _, n in BANDS:
            before, after = (
                [r for r in series if int(r["step"]) == s and int(r["band_m"]) == band]
                for s in [0, chosen.step]
            )
            hz = [float(r["MHz"]) for r in before]
            if hz != [float(r["MHz"]) for r in after] or len(set(hz)) != n or len(hz) != n:
                raise ValueError(f"unpaired frequency sweep for {band} m")
            x, y = ([float(r["gain_60_15"]) for r in group] for group in (before, after))
            deltas = [10 * math.log10(b / a) for a, b in zip(x, y, strict=True)]
            means.append((mean(x), mean(y)))
            yield dict(
                factor=k,
                drive_parts=parts,
                band_m=band,
                start=mean(x),
                selected=mean(y),
                delta_dB=10 * math.log10(mean(y) / mean(x)),
                frequencies=n,
                improved=sum(direction(a, b) > 0 for a, b in zip(x, y, strict=True)),
                min_dB=min(deltas),
                max_dB=max(deltas),
            )
        # Weight bands equally, independent of the number of samples per band.
        a, b = map(mean, zip(*means, strict=True))
        yield dict(
            factor=k,
            drive_parts=parts,
            band_m="equal",
            start=a,
            selected=b,
            delta_dB=10 * math.log10(b / a),
        )


def report(records, stream):
    writer = None
    for row in records:
        if writer is None:
            writer = csv.DictWriter(stream, fieldnames=list(row), lineterminator="\n")
            writer.writeheader()
        writer.writerow({k: f"{v:.13g}" if isinstance(v, float) else v for k, v in row.items()})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bands", action="store_true", help="summarize station.csv instead")
    report(bands() if parser.parse_args().bands else comparisons(), sys.stdout)
