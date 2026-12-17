"""Compare selected sections of two voltage-driven NEC-2 listings."""

import argparse
import json
from pathlib import Path

from .reports import compare_reports, read_report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("candidate", type=Path)
    args = parser.parse_args(argv)
    try:
        expected = read_report(args.reference.read_bytes().decode("ascii"))
        actual = read_report(args.candidate.read_bytes().decode("ascii"))
        errors = compare_reports(actual, expected)
    except (ValueError, OSError) as e:
        parser.exit(2, f"Uncomparable reports: {e}\n")
    print(json.dumps(errors, sort_keys=True, indent=2, allow_nan=False))
    if errors["different_fields"] or errors["width_differences"]:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
