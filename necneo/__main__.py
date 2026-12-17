"""File adapter for the NEC-2 simulation backend."""

import argparse
import sys
from pathlib import Path
from time import process_time

from .backend import execute
from .cards import DIALECTS, Unsupported
from .files import write_outputs
from .kernels.somnec import read_grid
from .ngf import read_green
from .program import parse_program
from .writer import LAYOUTS, report_layout


def main(argv=None):
    parser = argparse.ArgumentParser(prog="nec-neo", description="Run a NEC-2 antenna deck.")
    parser.add_argument("deck", help="NEC-2 input file or - for stdin")
    parser.add_argument("-o", "--output", type=Path, help="new report file (default stdout)")
    parser.add_argument("--dialect", choices=DIALECTS, default="free")
    parser.add_argument("--layout", choices=LAYOUTS, help="override the report layout")
    parser.add_argument(
        "--ground-table", type=Path, help="use an explicit double-precision SOMNEC file for GN 2"
    )
    parser.add_argument("--green-file", type=Path, help="read a saved WG file for a GF job")
    parser.add_argument(
        "--artifact-dir",
        type=Path,
        help="existing directory for WG, PL and GE files (default beside report, or cwd with stdout)",
    )
    args = parser.parse_args(argv)
    try:
        data = sys.stdin.buffer.read() if args.deck == "-" else Path(args.deck).read_bytes()
        grid = read_grid(args.ground_table) if args.ground_table else None
        green = read_green(args.green_file.read_bytes()) if args.green_file else None
        layout = report_layout(args.dialect, args.layout)
        start = process_time()
        program = parse_program(data, dialect=args.dialect, green=green)
        write_outputs(
            program,
            execute(program, ground_table=grid),
            layout,
            output=args.output,
            artifact_dir=args.artifact_dir,
            stdout=sys.stdout.buffer if args.output is None else None,
            elapsed=process_time() - start,
        )
    except Unsupported as exc:
        print(f"nec-neo: unsupported: {exc}", file=sys.stderr)
        return 3
    except (ValueError, ArithmeticError, OSError) as exc:
        print(f"nec-neo: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
