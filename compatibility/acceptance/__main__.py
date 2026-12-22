"""Score an Antsolve development build against pinned historical Fortran listings."""

import argparse
from pathlib import Path

from .inventory import fixtures
from .scorecard import evaluate, regressions, write


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--study", type=Path, required=True, help="root of the historical replay")
    parser.add_argument(
        "--output", type=Path, required=True, help="destination for three TSV files"
    )
    parser.add_argument(
        "--suite", choices=("inventory", "public", "smoke", "variants"), default="inventory"
    )
    parser.add_argument("--profile", choices=("fixed", "free", "both"), default="both")
    parser.add_argument("--case", action="append", default=[], help="repeat a name or group/name")
    parser.add_argument("--require-all", action="store_true", help="fail for any non-passing model")
    parser.add_argument(
        "--check-baseline", action="store_true", help="fail if a previously passing model regresses"
    )
    args = parser.parse_args(argv)
    suite = "inventory" if args.suite == "public" else args.suite
    evidence = Path(__file__).with_name("evidence").resolve()
    if args.output.resolve().is_relative_to(evidence):
        parser.error("choose an output directory outside the checked-in evidence")
    try:
        cases = fixtures(args.suite, args.profile, args.case)
    except ValueError as exc:
        parser.error(str(exc))
    from antsolve import Unsupported
    from antsolve.compat import simulate

    results = [evaluate(f, args.study, simulate, unsupported=Unsupported) for f in cases]
    failures = []
    if args.check_baseline:
        failures = regressions(evidence / suite / "scorecard.tsv", results)
        if suite in ("smoke", "inventory"):
            # Phase 2 inherited the original variant scorecard unchanged.
            failures.extend(regressions(evidence / "phase2" / suite / "scorecard.tsv", results))
        failures.extend(regressions(evidence / "phase3" / suite / "scorecard.tsv", results))
        failures = list(dict.fromkeys(failures))
    counts = write(args.output, results)
    print(f"Development only, {args.suite} suite. Details in {args.output}")
    for row in counts:
        if row["family"] == "all" and (row["cohort"] == "all" or args.suite == "inventory"):
            print(
                f"{row['profile']:5} {row['cohort']:10} {row['passed']}/{row['models']} models passed"
            )
    for message in failures:
        print(f"Regression: {message}")
    if failures:
        return 1
    if args.require_all:
        return int(any(not r.score.passed for r in results))
    return int(any(r.status in ("missing_reference", "reference_error", "error") for r in results))


if __name__ == "__main__":
    raise SystemExit(main())
