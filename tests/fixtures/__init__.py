"""Small, offline antenna cases shared by solver tests."""

from pathlib import Path

FIXTURES = Path(__file__).resolve().parent
EXAMPLES = FIXTURES.parents[1] / "examples"
PUBLIC = FIXTURES / "public"
PRINTED = FIXTURES / "printed"


def model(name, *, fixed=False):
    """Use the published half-wave examples for both dialects."""
    if name == "half":
        return EXAMPLES / ("half-fixed.nec" if fixed else "half.nec")
    return FIXTURES / ("fixed" if fixed else "free") / f"{name}.nec"
