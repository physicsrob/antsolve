"""Match both distribution files to the checkout and the wheel to a completed replay."""

from argparse import ArgumentParser
from hashlib import sha256
import json
from pathlib import Path

from .check_release import verify_pair

# Programs passing / total in compatibility-dev6 (docs/qualification.md).
# The replay also checks regressions by program, even when the total improves.
SCORES = {
    "smoke": (12, 12),
    "inventory": (138, 150),
    "variants": (192, 192),
    "first": (104, 105),
    "second": (80, 82),
    "spot": (5, 5),
}


def verify(wheel, summary):
    digest = sha256(wheel.read_bytes()).hexdigest()
    if not isinstance(summary, dict):
        raise ValueError("expected a replay summary object")
    if summary.get("wheel") != wheel.name or summary.get("wheel_sha256") != digest:
        raise ValueError(f"replay did not test {wheel.name} with SHA-256 {digest}")
    if (
        summary.get("baseline") != "compatibility-dev6"
        or summary.get("solver") != "nec2"
        or type(summary.get("regressions")) is not int
        or summary.get("regressions") != 0
    ):
        raise ValueError("expected a successful NEC-2 replay against compatibility-dev6")
    suites = summary.get("suites", {})
    if not isinstance(suites, dict) or suites.keys() != SCORES.keys():
        raise ValueError("unexpected or missing replay suites")
    for name, (minimum, models) in SCORES.items():
        row = suites[name]
        if (
            not isinstance(row, dict)
            or type(row.get("models")) is not int
            or row.get("models") != models
            or type(row.get("passed")) is not int
            or not minimum <= row["passed"] <= models
            or row.get("regressions") != []
        ):
            raise ValueError(f"incomplete or failing replay suite {name}")

    result = verify_pair(wheel)
    if result["wheel_sha256"] != digest:
        raise ValueError("wheel changed during verification")
    return result


def main():
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("wheel", type=Path, help="wheel beside the source archive and .sha256 file")
    cli.add_argument("summary", type=Path, help="summary.json from make check-compatibility")
    args = cli.parse_args()
    try:
        summary = json.loads(args.summary.read_bytes())
        result = verify(args.wheel, summary)
    except (OSError, ValueError) as exc:
        cli.error(str(exc))
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
