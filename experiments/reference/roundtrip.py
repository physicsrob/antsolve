"""Write two independently parsed dialects, rerun them and measure formatting losses."""

import csv

import numpy as np
import PyNEC

from .deck import legacy_port, parse, read_port
from .engine import normrel, run
from .models import MODELS, RESULTS, ROOT, corpus


def checks():
    for name, m in corpus():
        folder = RESULTS if m.n < 200 else ROOT / ".build/snapshots"
        with np.load(folder / (name + ".npz")) as ref:
            for style in ["free", "fixed"]:
                folder2 = MODELS if style == "free" else MODELS.parent / "fixed"
                folder2.mkdir(exist_ok=True)
                path = folder2 / (name + ".nec")
                path.write_text(m.deck(name, style))
                clone = parse(path.read_text(), style)
                out, _ = run(PyNEC, clone)
                error = 0.0
                for (tag, local, v), z in zip(m.sources, out["impedance"], strict=True):
                    # Tag-relative source index on input, absolute segment on output.
                    seg = [
                        i + 1
                        for i, t in enumerate(
                            np.repeat([w.tag for w in m.wires], [w.n for w in m.wires])
                        )
                        if t == tag
                    ][local - 1]
                    data = read_port(legacy_port(tag, seg, v, v / z))
                    error = max(error, abs(complex(*data[2][4:6]) / z - 1))
                yield dict(
                    name=name,
                    style=style,
                    max_width=max(map(len, path.read_text().splitlines())),
                    impedance_rel=normrel(out["impedance"], ref["impedance"]),
                    current_rel=normrel(out["currents"], ref["currents"]),
                    gain_abs_db=abs(out["gain"] - ref["gain"])[
                        ref["gain"] > ref["gain"].max() - 60
                    ].max(),
                    output_row_rel=error,
                )


if __name__ == "__main__":
    with open(RESULTS / "roundtrip.csv", "w") as f:
        for i, row in enumerate(checks()):
            if not i:
                writer = csv.DictWriter(f, row.keys())
                writer.writeheader()
            writer.writerow(row)
