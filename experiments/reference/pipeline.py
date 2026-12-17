"""Feed serialized input to the prototype and independently scan its report."""

import csv
import re

import numpy as np

from ..check_reports import check, load_pack, passed
from .engine import normrel
from .external import ports
from .listing import render
from .models import MODELS, RESULTS, ROOT, corpus
from .nbs import PREFIX, decks


def scan(text):
    # All slices are one-based Fortran widths converted to Python offsets.
    rows, pattern, power = [], [], {}
    part = None
    for line in text.splitlines():
        title = " ".join(line.replace("-", " ").split())
        if title in ("CURRENTS AND LOCATION", "POWER BUDGET", "RADIATION PATTERNS"):
            part = title
        elif part == "CURRENTS AND LOCATION" and re.match(r"^\s*\d", line):
            if len(line) != 93:
                raise ValueError("Wrong current row width")
            rows.append((int(line[1:6]), int(line[6:11]), float(line[48:60]), float(line[60:72])))
        elif part == "POWER BUDGET" and "=" in line:
            key, value = line.split("=", 1)
            power[key.strip()] = float(value.split()[0])
        elif part == "RADIATION PATTERNS" and re.match(r"^\s*\d", line):
            if len(line) != 120:
                raise ValueError("Wrong far-field row width")
            pattern.append(
                [
                    float(line[a:b])
                    for a, b in [
                        (1, 8),
                        (8, 17),
                        (36, 44),
                        (72, 87),
                        (87, 96),
                        (96, 111),
                        (111, 120),
                    ]
                ]
            )
    return list(ports(text)), np.asarray(rows), power, np.asarray(pattern)


def measure(text, style, job, ref, expected=None, **options):
    report = render(text, style, **options)
    if expected is not None:
        screen = check(report, expected, job.ground)
        if not passed(screen):
            raise ValueError(f"Portable checker failed: {screen}")
    printed, wires, power, pattern = scan(report)
    nt, np_ = ref["gain"].shape
    if len(printed) != len(job.sources) or len(wires) != job.n or len(pattern) != nt * np_:
        raise ValueError("Incomplete report")
    tags = np.repeat([w.tag for w in job.wires], [w.n for w in job.wires])
    np.testing.assert_array_equal(wires[:, 0], np.arange(job.n) + 1)
    np.testing.assert_array_equal(wires[:, 1], tags)
    for (tag, seg, _), (st, local, _) in zip(printed, job.sources, strict=True):
        if tag != st or seg != np.flatnonzero(tags == st)[local - 1] + 1:
            raise ValueError("Wrong port number")
    np.testing.assert_array_equal(pattern[:, 0], np.tile(3 * np.arange(nt), np_))
    np.testing.assert_array_equal(pattern[:, 1], np.repeat(6 * np.arange(np_), nt))

    def grid(q):
        return q.reshape(np_, nt).T

    z = np.array([p[2] for p in printed])
    gain = grid(pattern[:, 2])
    mask = ref["gain"] > ref["gain"].max() - 60
    field = np.stack(
        [grid(pattern[:, k] * np.exp(1j * np.deg2rad(pattern[:, k + 1]))) for k in (3, 5)]
    )
    return dict(
        ports=len(printed),
        currents=len(wires),
        directions=len(pattern),
        bytes=len(report),
        port_rel=normrel(z, ref["impedance"]),
        current_rel=normrel(wires[:, 2] + 1j * wires[:, 3], ref["currents"]),
        power_rel=abs(power["INPUT POWER"] / ref["input_power"].sum() - 1),
        field_rel=normrel(field, np.stack([ref["etheta"], ref["ephi"]])),
        gain_max_db=abs(gain[mask] - ref["gain"][mask]).max(),
    )


def study(**options):
    references = {style: load_pack(MODELS.parent, style) for style in ("free", "fixed")}
    for name, job in corpus():
        if job.ground == 2:
            continue
        folder = RESULTS if job.n < 200 else ROOT / ".build/snapshots"
        with np.load(folder / (name + ".npz")) as saved:
            ref = dict(saved)
        for style, root in [("free", MODELS), ("fixed", MODELS.parent / "fixed")]:
            text = (root / (name + ".nec")).read_text()
            yield dict(
                family="core",
                name=name,
                style=style,
                **measure(text, style, job, ref, references[style][name][1], **options),
            )
    import PyNEC

    from .engine import run

    for name, job in decks():
        ref, _ = run(PyNEC, job)
        for style in ("free", "fixed"):
            text = (PREFIX / style / (name + ".nec")).read_text()
            yield dict(
                family="nbs", name=name, style=style, **measure(text, style, job, ref, **options)
            )


if __name__ == "__main__":
    with (RESULTS / "pipeline.csv").open("w") as f:
        for i, row in enumerate(study()):
            if not i:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
            f.flush()
            print(i, row["name"], row["style"], row["port_rel"], row["gain_max_db"], flush=True)
