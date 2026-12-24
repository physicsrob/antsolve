"""A controlled single-card perturbation, separate from all compatibility counts."""

from decimal import Decimal
from pathlib import Path
import re

from compatibility.models.corpus import historical_free

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
CASES = (
    "half",
    "short",
    "length_100",
    "parallel_lines",
    "horizontal_g1",
    "horizontal_g0",
    "inverted_v",
    "yagi",
    "funet-yagi",
)
NATIVE_C = Decimal("299800000")
TORCH_C = Decimal("299795637.69272923")
FR = re.compile(rb"(?m)^FR 0 1 0 0 (\d+\.\d*) (?=0\.)")


def source(name):
    if name not in CASES:
        raise ValueError("unreviewed input")
    public = name == "funet-yagi"
    folder = ROOT / "benchmarks/models"
    return (
        "public" if public else "study",
        "dx" if public else "core",
        historical_free(name) if public else (folder / (name + ".nec")).read_bytes(),
    )


def trials(data):
    """Change only the first real token in the sole FR record."""
    match = FR.search(data)
    if not match or len(re.findall(rb"(?m)^FR", data)) != 1:
        raise ValueError("expected exactly one reviewed single-frequency record")
    token = match[1].decode("ascii")
    frequency = Decimal(token)
    yield "original", token, data
    for label, multiplier in (("same_lambda", NATIVE_C / TORCH_C), ("reverse", TORCH_C / NATIVE_C)):
        shifted = format(frequency * multiplier, ".17g")
        yield label, shifted, data[: match.start(1)] + shifted.encode("ascii") + data[
            match.end(1) :
        ]
