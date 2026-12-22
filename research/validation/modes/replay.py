"""Check Cambridge CAM.65674 against original Touchstone transmissions.

Supply a directory containing the 15 listed files, or use --fetch to populate it.
Print a small set of diagnostics. No Antsolve model is used in these calculations.
"""

import argparse
import csv
from hashlib import sha256
from itertools import product
from pathlib import Path
from urllib.request import urlopen

import numpy as np

HERE = Path(__file__).resolve().parent
API = "https://api.repository.cam.ac.uk/server/api/core/bitstreams"


def originals(folder, fetch):
    with (HERE / "files.csv").open() as src:
        index = list(csv.DictReader(src))
    for row in index:
        path = folder / row["name"]
        missing = not path.exists()
        length = int(row["bytes"])
        if missing and fetch:
            url = f"{API}/{row['uuid']}/content"
            with urlopen(url, timeout=45) as stream:
                data = stream.read(length + 1)
        else:
            data = path.read_bytes()
        if len(data) != length or sha256(data).hexdigest() != row["sha256"]:
            raise ValueError(f"unexpected file or download for {path.name}")
        if missing:
            folder.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as dest:
                dest.write(data)


def load(folder, n):
    prefix = {2: "Two", 3: "Three"}[n] + "_Wire_"
    stored = np.loadtxt(folder / f"{prefix}Eigenvectors.csv", delimiter=",", skiprows=1)
    f = stored[:, 0]
    if not np.array_equal(f, np.linspace(50e6, 15e9, 1601)):
        raise ValueError("unexpected eigenvector frequencies")
    values = stored[:, 1:].reshape(len(f), n, 2, n)
    vectors = (values[:, :, 0] + 1j * values[:, :, 1]).transpose(0, 2, 1)
    np.testing.assert_allclose(np.linalg.norm(vectors, axis=1), 1, atol=1e-12, rtol=0)
    h = np.empty((len(f), n, n), complex)
    reciprocal = np.empty_like(h)
    for out, src in product(range(n), repeat=2):
        path = folder / f"{prefix}S{n + out + 1}{src + 1}.S2P"
        if path.read_text().splitlines()[4].upper().split() != "# HZ S DB R 50".split():
            raise ValueError("unexpected Touchstone format")
        rows = np.loadtxt(path, skiprows=5)
        np.testing.assert_array_equal(rows[:, 0], f)
        # Rows are output wires, columns input wires. Use measured S12 to
        # estimate the same paths by reciprocity, without interchanging indices.
        for matrix, col in ((h, 3), (reciprocal, 5)):
            db = rows[:, col]
            angle = np.deg2rad(rows[:, col + 1])
            matrix[:, out, src] = 10 ** (db / 20) * np.exp(1j * angle)
    return f, vectors, h, reciprocal


def residual(h, vectors):
    """Norm of the part of each H v not parallel to v, divided by norm of H."""
    out = h @ vectors
    along = np.sum(vectors.conj() * out, axis=1, keepdims=True)
    return (
        np.linalg.norm(out - along * vectors, axis=1)
        / np.linalg.norm(h, axis=(1, 2))[:, None]
    )


def leakage(h):
    """Balanced input on 1,2. Common power fraction of the corresponding output pair in dB."""
    through = (h[:, :2, 0] - h[:, :2, 1]) / np.sqrt(2)
    common = through.sum(axis=1) / np.sqrt(2)
    return 20 * np.log10(abs(common) / np.linalg.norm(through, axis=1))


def analyze(folder, n):
    f, v, h, reverse = load(folder, n)
    raw = residual(h, v)
    vectors = v.copy()
    if n == 3:
        vectors[:, :, 1] = vectors[:, :, 1].conj()
    fixed = residual(h, vectors)
    if not np.all(fixed < 1e-12):
        raise ArithmeticError("transfer matrix does not reproduce the stored modes")
    if np.min(abs(np.linalg.det(vectors))) < 0.01:
        raise ArithmeticError("dependent modal columns")
    print(n, "wires,", len(f), "frequency samples")
    print("  maximum raw residual per mode", [f"{x:.3g}" for x in raw.max(axis=0)])
    print(f"  maximum residual using documented conventions {fixed.max():.3g}")
    print(
        f"  maximum using the transposed matrix {residual(h.transpose(0, 2, 1), vectors).max():.3g}"
    )
    for limit in [1, 5] if n == 2 else [1, 2.5]:
        ok = f <= limit * 1e9
        a, b = leakage(h[ok]), leakage(reverse[ok])
        print(
            f"  through {limit:g} GHz ({ok.sum()} samples), common fraction in dB"
            f", median {np.median(a):.2f}, p95 {np.percentile(a, 95):.2f}"
            f", reciprocal median {np.median(b):.2f}, p95 absolute difference"
            f" {np.percentile(abs(a - b), 95):.2f}"
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    originals(args.folder, args.fetch)
    for size in (2, 3):
        analyze(args.folder, size)
