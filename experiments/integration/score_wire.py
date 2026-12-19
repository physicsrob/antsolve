"""Compare one 3x3 complex wire integral and its angular derivative per fixture."""

import json
from pathlib import Path
import numpy as np


def fixtures(path=Path(__file__).with_name("wire_reference.json")):
    data = json.loads(path.read_text())
    for row in data["cases"]:
        inputs = {k: row[k] for k in ("delta", "u", "v", "w", "S", "T", "a")}
        target = np.array([row["M"], row["dM"]], dtype=float)
        yield row["label"], inputs, target[..., 0] + 1j * target[..., 1]


def score(evaluate):
    """Call evaluate(**geometry) -> M, dM where dv/dtheta = w in radians."""
    for label, inputs, expected in fixtures():
        M, dM = evaluate(**inputs)
        actual = np.array([M, dM], dtype=np.complex128)
        if actual.shape != expected.shape or not np.isfinite(actual).all():
            raise ValueError(f"{label} returned invalid matrices")
        error = np.abs(actual - expected)
        absolute = error.max(axis=(1, 2))
        relative = np.linalg.norm(error, axis=(1, 2)) / np.maximum(
            1.0, np.linalg.norm(expected, axis=(1, 2))
        )
        yield label, absolute, relative


def print_scores(evaluate):
    print("case              max |err M|  max |err dM|  scaled M     scaled dM")
    for label, abs_err, scaled in score(evaluate):
        print(
            f"{label:17s} {abs_err[0]:.4e}   {abs_err[1]:.4e}    {scaled[0]:.4e}   {scaled[1]:.4e}"
        )
