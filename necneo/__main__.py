"""File adapter for the NEC-2 simulation backend."""

import argparse
import os
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

from . import Unsupported, read_grid, simulate
from .program import DIALECTS
from .writer import LAYOUTS


def _publish(path, data):
    """Publish the complete report without replacing an existing path."""
    with NamedTemporaryFile(dir=path.parent) as scratch:
        scratch.write(data)
        scratch.flush()
        os.link(scratch.name, path)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="nec-neo", description="Run a NEC-2 antenna deck.")
    parser.add_argument("deck", help="NEC-2 input file or - for stdin")
    parser.add_argument("-o", "--output", type=Path, help="new report file (default stdout)")
    parser.add_argument("--dialect", choices=DIALECTS, default="free")
    parser.add_argument("--layout", choices=LAYOUTS, help="override the report layout")
    parser.add_argument(
        "--ground-table", type=Path, help="use an explicit double-precision SOMNEC file for GN 2"
    )
    args = parser.parse_args(argv)
    try:
        data = sys.stdin.buffer.read() if args.deck == "-" else Path(args.deck).read_bytes()
        grid = read_grid(args.ground_table) if args.ground_table else None
        report = simulate(
            data, dialect=args.dialect, layout=args.layout, ground_table=grid
        ).listing.encode("ascii")
        if args.output is None:
            sys.stdout.buffer.write(report)
        else:
            _publish(args.output, report)
    except Unsupported as exc:
        print(f"nec-neo: unsupported: {exc}", file=sys.stderr)
        return 3
    except (ValueError, ArithmeticError, OSError) as exc:
        print(f"nec-neo: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
