"""Recreate the five source series and the nominated trials as bounded native decks."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from antsolve.compat import simulate
from compatibility.acceptance import compare
from compatibility.acceptance.reserve import build_hashes
from compatibility.fortran import driver
from compatibility.printed import replay
from compatibility.reports import read_report
from experiments.reference.deck import fixed, real_token

from .compare import nominations, rows
from .drive import drives
from .fixtures import HERE, NAMES
from .subdivision import refined


def controls():
    predictions = rows(HERE / "evidence" / "predictions.csv")
    for name in NAMES:
        for k, drive, model in drives(name):
            yield name, f"{drive}-{k}", model
        nominated = {
            tuple(sorted(nominations(name, predictions, rank)[:k]))
            for k in (1, 2)
            for rank in ("rank", "flux_rank")
        }
        for ids in sorted(nominated):
            label = "split-" + "+".join(map(str, ids))
            yield name, label, refined(name, selected=ids)


def free(card):
    """Fit interpolated endpoints in the NEC2DX 20-character numeric buffer."""
    n = 2 if card[0] in ("GW", "GE") else 4
    return " ".join(str(x) if j <= n else real_token(x, 14) for j, x in enumerate(card))


def deck(model, historical):
    if not (model.ground == -1 and 1 <= model.n <= 300 and 1 <= len(model.sources) <= 4):
        raise ValueError("outside the free-space controls")
    cards = [("GW", w.tag, w.n, *w.a, *w.b, w.radius) for w in model.wires]
    cards.extend([("GE", 0, 0), ("FR", 0, 1, 0, 0, model.f)])
    for tag, segment, voltage in model.sources:
        if voltage.imag:
            raise ValueError("expected the in-phase controls")
        cards.append(("EX", 0, tag, segment, 0, voltage.real))
    # Two-degree full sphere. The last digit requests an average without pattern rows.
    cards.extend([("RP", 0, 91, 181, 1002, 0.0, 0.0, 2.0, 2.0), ("EN",)])
    lines = map(fixed if historical else free, cards)
    return ("CE\n" + "\n".join(lines) + "\n").encode("ascii")


def reference(build, data, historical):
    with TemporaryDirectory() as temp:
        if historical:
            return replay.execute(build / "printed", Path(temp), "nec", data)
        run = Path(temp) / "dx"
        text = driver.execute(build / "reference", run, driver.DX, data)
        if (run / "nec2dx.stderr").read_bytes():
            raise ValueError("unexpected NEC2DX diagnostic")
        return text


def read(text):
    tables = read_report(text).tables
    ((gain, angle),) = (t.rows[0] for t in tables if t.kind == "average")
    (budget,) = (t.rows for t in tables if t.kind == "power")
    if angle != 4 or budget[-1][0] != 100:
        raise ValueError("expected a full sphere and lossless reported budget")
    return budget[0][0], f"{100*gain:.4f}"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--build", type=Path, required=True, help="Parent of reference/ and printed/"
    )
    build = parser.parse_args().build.resolve()
    build_hashes(build)
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(
        (
            "case variant dialect segments deck_sha256 native_input_W native_ratio_pct "
            "candidate_input_W candidate_ratio_pct printed_fields different_fields "
            "behavior numerical layout"
        ).split()
    )
    for name, variant, model in controls():
        for historical in (False, True):
            dialect = "fixed-bz" if historical else "free"
            data = deck(model, historical)
            ref = reference(build, data, historical)
            listing = simulate(data, dialect=dialect).listing
            result = compare(ref, listing, deck=data)
            if not result.passed:
                print(name, variant, dialect, result, file=sys.stderr)
            writer.writerow(
                [
                    name,
                    variant,
                    dialect,
                    model.n,
                    sha256(data).hexdigest(),
                    *read(ref),
                    *read(listing),
                    result.printed_fields,
                    result.different_fields,
                    result.behavior,
                    result.numerical,
                    result.layout,
                ]
            )


if __name__ == "__main__":
    main()
