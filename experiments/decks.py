"""Build a self-contained, deterministic pack of public NEC input and check values."""

import argparse
import csv
import hashlib
import io
import zipfile

import numpy as np

from .reference.deck import parse
from .reference.engine import run
from .reference.models import MODELS, ROOT, corpus
from .report import inventory

BASE = MODELS.parent
ARCHIVE = BASE / "antsolve-decks.zip"
COLUMNS = [
    "name",
    "style",
    "tag",
    "local",
    "segment",
    "V_re",
    "V_im",
    "I_re",
    "I_im",
    "R_ohm",
    "X_ohm",
    "P_W",
    "peak_dBi",
    "theta_deg",
    "phi_deg",
    "sky_fraction",
]
PATHS = {"free": MODELS, "fixed": BASE / "fixed"}


def rows():
    # Collect directly from the serialized deck, with no diagnostic hooks.
    import PyNEC

    for name, m in corpus():
        for style, root in PATHS.items():
            deck = (root / (name + ".nec")).read_text()
            if deck != m.deck(name, style):
                raise ValueError(f"Stale deck {style} {name}")
            job = parse(deck, style)
            out, _ = run(PyNEC, job)
            tags = np.repeat([w.tag for w in job.wires], [w.n for w in job.wires])
            gain = out["gain"]
            i, j = np.unravel_index(gain.argmax(), gain.shape)
            for (tag, local, v), z, p in zip(
                job.sources, out["impedance"], out["input_power"], strict=True
            ):
                seg = np.flatnonzero(tags == tag)[local - 1] + 1
                current = out["currents"][seg - 1]
                np.testing.assert_allclose(current * z, v, rtol=1e-10)
                np.testing.assert_allclose((v * current.conjugate()).real / 2, p, rtol=1e-10)
                yield [
                    name,
                    style,
                    tag,
                    local,
                    seg,
                    v.real,
                    v.imag,
                    current.real,
                    current.imag,
                    z.real,
                    z.imag,
                    p,
                    gain[i, j],
                    3 * i,
                    6 * j,
                    out["sky_fraction"],
                ]


def generate():
    # The report screen verifies the input digests before make report runs.
    inventory()
    stream = io.StringIO()
    writer = csv.writer(stream)
    writer.writerow(COLUMNS)
    writer.writerows(rows())
    (BASE / "checks.csv").write_bytes(stream.getvalue().encode("ascii"))


def assets():
    from .reference.guide import fixture
    from .reference.height_sweep import BASE as HEIGHTS
    from .reference.height_sweep import cases as height_cases
    from .reference.networks import BASE as NETWORKS
    from .reference.networks import cases as network_cases
    from .reference.networks import serialize

    yield "README.md", (ROOT / "benchmarks/README.md").read_bytes()
    yield "inventory.csv", (BASE / "inventory.csv").read_bytes()
    yield "checks.csv", (BASE / "checks.csv").read_bytes()
    yield "guide/checks.csv", (BASE / "results/guide.csv").read_bytes()
    yield "heights/checks.csv", (BASE / "results/height_sweep.csv").read_bytes()
    for name, model in height_cases():
        for style in PATHS:
            path = f"{style}/{name}.nec"
            raw = (HEIGHTS / path).read_bytes()
            if raw != model.deck(name, style).encode("ascii"):
                raise ValueError(f"Unexpected height test in {path}")
            yield "heights/" + path, raw
    yield "networks/checks.csv", (BASE / "results/networks.csv").read_bytes()
    for name, model, cards in network_cases():
        for style in PATHS:
            path = f"{style}/{name}.nec"
            raw = (NETWORKS / path).read_bytes()
            if raw != serialize(name, model, cards, style).encode("ascii"):
                raise ValueError(f"Unexpected circuit data in {path}")
            yield "networks/" + path, raw
    for style in PATHS:
        path = f"guide/example1_{style}.nec"
        raw = (BASE / path).read_bytes()
        if raw != fixture(style).encode("ascii"):
            raise ValueError(f"Unexpected guide data in {path}")
        yield path, raw
    for name, m in sorted(corpus()):
        for style, root in PATHS.items():
            raw = (root / (name + ".nec")).read_bytes()
            if raw != m.deck(name, style).encode("ascii"):
                raise ValueError(f"Unexpected content in {style} {name}")
            yield f"{root.name}/{name}.nec", raw


def supplement():
    from .reference.nbs import PREFIX, decks

    yield "README.md", (PREFIX / "README.md").read_bytes()
    yield "nbs.csv", (PREFIX / "nbs.csv").read_bytes()
    for name, job in decks():
        for style in ("free", "fixed"):
            path = f"{style}/{name}.nec"
            raw = (PREFIX / path).read_bytes()
            if raw != job.deck("NBS_688_" + name, style).encode("ascii"):
                raise ValueError(f"Unexpected content in {path}")
            yield path, raw


def pack(archive, payload):
    with zipfile.ZipFile(archive, "w") as z:
        for path, data in sorted(payload.items()):
            record = zipfile.ZipInfo(path, (2026, 12, 16, 0, 0, 0))
            record.create_system = 3
            record.external_attr = 0o100644 << 16
            z.writestr(record, data, compress_type=zipfile.ZIP_DEFLATED, compresslevel=9)
    with zipfile.ZipFile(archive) as z:
        if z.testzip() is not None or {k: z.read(k) for k in z.namelist()} != payload:
            raise ValueError("Corrupt deck archive")
    print(archive.name, len(payload), "files", hashlib.sha256(archive.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true", help="run PyNEC on all serialized decks")
    if parser.parse_args().generate:
        generate()
    else:
        inventory()
        pack(ARCHIVE, dict(assets()))
        pack(BASE / "nbs-688.zip", dict(supplement()))
