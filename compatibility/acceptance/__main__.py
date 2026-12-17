"""Score a NEC-Neo development build against pinned historical Fortran listings."""

import argparse
from pathlib import Path

from .inventory import fixtures
from .scorecard import evaluate, write


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, required=True, help="root of the historical replay")
    parser.add_argument(
        "--output", type=Path, required=True, help="destination for three TSV files"
    )
    parser.add_argument("--suite", choices=("inventory", "public", "smoke"), default="inventory")
    parser.add_argument("--profile", choices=("fixed", "free", "both"), default="both")
    parser.add_argument("--case", action="append", default=[], help="repeat a name or group/name")
    parser.add_argument("--require-all", action="store_true", help="fail for any non-passing model")
    args = parser.parse_args(argv)
    try:
        cases = fixtures(args.suite, args.profile, args.case)
    except ValueError as exc:
        parser.error(str(exc))
    from necneo import Unsupported, simulate

    results = [evaluate(f, args.study, simulate, unsupported=Unsupported) for f in cases]
    counts = write(args.output, results)
    print(f"Development only, {args.suite} suite. Details in {args.output}")
    for row in counts:
        if row["family"] == "all" and (row["cohort"] == "all" or args.suite == "inventory"):
            print(
                f"{row['profile']:5} {row['cohort']:10} {row['passed']}/{row['models']} models passed"
            )
    if args.require_all:
        return int(any(not r.score.passed for r in results))
    return int(any(r.status in ("missing_reference", "reference_error", "error") for r in results))


if __name__ == "__main__":
    raise SystemExit(main())
