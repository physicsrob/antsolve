"""Replay the frozen start, first and selected designs in both historical programs."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path
import sys

from compatibility.acceptance import compare
from compatibility.acceptance.reserve import build_hashes
from compatibility.fortran import driver
from compatibility.fortran.pilot import listing_hash
from compatibility.reports import read_report
from compatibility.validation.mesh.replay import reference
from experiments.reference.deck import fixed, real_token
from antsolve.compat import simulate

from .rebuild import EVIDENCE, MESHES, frequencies, rebuild, training

DIALECTS = ("free", "fixed-bz")
ANGLES = {"yagi": (90.0, 0.0), "doublet": (75.0, 60.0)}
TRANSFER = ("R_ohm", "X_ohm", "accepted_W", "metric", "score")


def free(card):
    # Reuse one spelling for shared endpoints. The Yagi can have four long
    # coordinates on one GW. Keep each record within 80 and each token within 20.
    n = 2 if card[0] in ("GW", "GE") else 4
    return " ".join(str(x) if j <= n else real_token(x, 11) for j, x in enumerate(card))


def deck(name, model, dialect):
    """Only the bounded, uniformly excited wire fixtures from the direct rebuild."""
    parts = len(model.sources)
    if not (
        dialect in DIALECTS
        and 1 <= model.n <= 300
        and all(w.n > 0 and w.radius == 0.001 for w in model.wires)
        and not (model.patches or model.loads or model.ek or model.screen)
        and model.ge == 0
        and model.ground == (0 if name == "doublet" else -1)
        and model.soil == (13.0, 0.005)
        and model.f in frequencies(name)
        and parts in (1, 2, 4)
    ):
        raise ValueError("outside the design controls")
    tag = model.sources[0][0]
    (drive,) = (w for w in model.wires if w.tag == tag)
    if drive.n != parts or model.sources != tuple((tag, j + 1, 1 / parts) for j in range(parts)):
        raise ValueError("expected equal shares of the 1 V drive")

    cards = [("GW", w.tag, w.n, *w.a, *w.b, w.radius) for w in model.wires]
    cards.extend([("GE", 0, 0), ("FR", 0, 1, 0, 0, model.f)])
    if model.ground == 0:
        cards.append(("GN", 0, 0, 0, 0, *model.soil))
    cards.extend(("EX", 0, t, j, 0, v.real) for t, j, v in model.sources)
    cards.append(("XQ", 0, 0, 0, 0) if name == "dipole" else ("RP", 0, 1, 1, 0, *ANGLES[name]))
    cards.append(("EN",))
    lines = map(fixed if dialect == "fixed-bz" else free, cards)
    data = ("CE\n" + "\n".join(lines) + "\n").encode("ascii")
    # The I3 preflight checks fixed fields without widening the GW tag.
    profile = driver.I3 if dialect == "fixed-bz" else driver.DX
    if driver.prepare(data, profile) != (data, None):
        raise ValueError("unexpected input conversion or ground file request")
    return data


def read(name, model, text):
    """Recover the 1 V port and the requested score from the printed rows."""
    report = read_report(text)
    (feeds,) = (t.rows for t in report.tables if t.kind == "feed")
    (budget,) = (t.rows for t in report.tables if t.kind == "power")
    patterns = [t.rows for t in report.tables if t.kind == "RP"]
    tag = model.sources[0][0]
    offset = sum(w.n for w in model.wires if w.tag < tag)
    expected = tuple((t, offset + j, v.real, v.imag) for t, j, v in model.sources)
    if report.segment_counts() != [model.n] or tuple(r[:4] for r in feeds) != expected:
        raise ValueError("unexpected segment count, source identity or excitation")
    currents = [complex(*r[4:6]) for r in feeds]
    powers = [r[10] for r in feeds]
    accepted = sum(powers)
    z = len(currents) / sum(currents)

    db = et = ep = None
    if name == "dipole":
        if patterns:
            raise ValueError("unexpected dipole pattern")
        metric = -abs((z - 50) / (z + 50)) ** 2
    else:
        ((row,),) = patterns
        if row[:2] != ANGLES[name] or row[4] == -999.99:
            raise ValueError("missing requested gain")
        db, et, ep = row[4], row[8], row[10]
        metric = 10 ** (db / 10)
    return dict(
        untimed_sha256=listing_hash(text),
        currents_A=" ".join(map(str, currents)),
        powers_W=" ".join(map(str, powers)),
        R_ohm=z.real,
        X_ohm=z.imag,
        accepted_W=accepted,
        budget_W=budget[0][0],
        total_dB=db,
        rE_theta_V=et,
        rE_phi_V=ep,
        metric=metric,
    )


def transfer():
    with (EVIDENCE / "transfer.csv").open(newline="") as stream:
        return {
            (
                r["problem"],
                int(r["step"]),
                int(r["factor"]),
                int(r["drive_parts"]),
                float(r["MHz"]),
            ): r
            for r in csv.DictReader(stream)
        }


def replay_design(build, direct, name, trial, k, parts, dialect):
    rows = []
    for mhz in frequencies(name):
        model = rebuild(name, trial.values, k, parts, mhz)
        data = deck(name, model, dialect)
        ref = reference(build, data, dialect == "fixed-bz")
        candidate = simulate(data, dialect=dialect).listing
        result = compare(ref, candidate, deck=data)
        key = (name, trial.step, k, parts, mhz)
        if not result.passed:
            print(key, dialect, result, file=sys.stderr)
        row = dict(
            problem=name,
            step=trial.step,
            factor=k,
            drive_parts=parts,
            selected=int(trial.selected),
            MHz=mhz,
            segments=model.n,
            dialect=dialect,
            deck_sha256=sha256(data).hexdigest(),
        )
        match = direct[key]
        if int(match["segments"]) != model.n or int(match["selected"]) != trial.selected:
            raise ValueError(f"inconsistent transfer row for {key}")
        row.update({f"transfer_{field}": match[field] for field in TRANSFER})
        for label, text in (("native", ref), ("candidate", candidate)):
            row.update({f"{label}_{field}": v for field, v in read(name, model, text).items()})
        row.update(
            printed_fields=result.printed_fields,
            different_fields=result.different_fields,
            behavior=result.behavior,
            numerical=result.numerical,
            layout=result.layout,
            effects=result.effects,
            note=result.note,
        )
        rows.append(row)
    for label in ("native", "candidate"):
        score = sum(r[f"{label}_metric"] for r in rows) / len(rows)
        for r in rows:
            r[f"{label}_score"] = score
    return rows


def replay(build):
    build_hashes(build)
    direct = transfer()
    for name, path in training():
        checkpoints = [t for t in path if t.step in (0, 1) or t.selected]
        for k, parts in MESHES:
            for trial in checkpoints:
                for dialect in DIALECTS:
                    yield from replay_design(build, direct, name, trial, k, parts, dialect)
            print(f"Replayed {name} {k=}, {parts=}", file=sys.stderr)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--build", type=Path, required=True, help="Parent of reference/ and printed/"
    )
    rows = list(replay(parser.parse_args().build.resolve()))
    writer = csv.DictWriter(sys.stdout, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({f: f"{v:.13g}" if isinstance(v, float) else v for f, v in row.items()})


if __name__ == "__main__":
    main()
