"""File adapter for the NEC-2 simulation backend."""

import argparse
import os
import sys
import warnings
from contextlib import contextmanager
from pathlib import Path
from time import process_time

from ._version import __version__
from .cards import DIALECTS, Unsupported
from .files import write_outputs
from .kernels.somnec import read_grid
from .program import _DEFAULT_MAX_ACTIONS, parse_program
from .results import _Calculation
from .solvers import NEC2, DefaultSolver, _default
from .solvers.accuracy import AccuracyWarning
from .solvers.resources import MatrixSizeWarning
from .writer import LAYOUTS, report_layout

_SOLVERS = {DefaultSolver.name: DefaultSolver, NEC2.name: NEC2, "galerkin": DefaultSolver}


@contextmanager
def _diagnostics():
    # Keep warnings off stdout and out of the NEC report itself.
    with warnings.catch_warnings():
        original = warnings.showwarning

        def show(message, category, *args, **kwargs):
            if issubclass(category, AccuracyWarning):
                print(f"antsolve: accuracy warning: {message}", file=sys.stderr)
            elif issubclass(category, MatrixSizeWarning):
                print(f"antsolve: matrix size warning: {message}", file=sys.stderr)
            else:
                original(message, category, *args, **kwargs)

        warnings.showwarning = show
        yield


def _report_path(value):
    # Path normalizes both "reports/" and "reports/." to "reports".
    # Check the original spelling before it can turn into a new regular file.
    if os.path.basename(value) in {"", ".", ".."}:
        raise argparse.ArgumentTypeError("specify a file name for the report")
    return Path(value)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="antsolve", description="Run a NEC-2 antenna deck.")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    parser.add_argument("deck", help="NEC-2 input file or - for stdin")
    parser.add_argument(
        "-o", "--output", type=_report_path, help="new report file (default stdout)"
    )
    method = parser.add_mutually_exclusive_group()
    method.add_argument(
        "--solver",
        choices=_SOLVERS,
        default=_default.name,
        help="select the default solver or NEC-2 compatibility mode. "
        "The earlier spelling galerkin selects the default solver.",
    )
    method.add_argument(
        "--compat",
        action="store_const",
        const="nec2",
        dest="solver",
        help="use NEC-2 compatibility mode (same as --solver nec2)",
    )
    parser.add_argument(
        "--subdivisions",
        type=int,
        metavar="N",
        default=1,
        help="internal pieces per input wire segment (default 1)",
    )
    parser.add_argument(
        "--max-actions",
        type=int,
        metavar="N",
        default=_DEFAULT_MAX_ACTIONS,
        help="maximum total actions across the deck (default %(default)s)",
    )
    parser.add_argument(
        "--max-matrix-mib",
        type=int,
        metavar="N",
        help="limit one dense matrix in MiB for the default solver. Peak memory can be higher.",
    )
    parser.add_argument("--dialect", choices=DIALECTS, default="free")
    parser.add_argument("--layout", choices=LAYOUTS, help="override the report layout")
    parser.add_argument(
        "--ground-table", type=Path, help="use an explicit double-precision SOMNEC file for GN 2"
    )
    parser.add_argument(
        "--green-file", type=Path, help="read a WG file saved with the same solver and cuts"
    )
    parser.add_argument(
        "--artifact-dir",
        type=Path,
        help="existing directory for WG, PL and GE files (default beside report, or cwd with stdout)",
    )
    args = parser.parse_args(argv)
    if args.subdivisions < 1:
        parser.error("--subdivisions must be a positive integer")
    if args.max_actions < 1:
        parser.error("--max-actions must be a positive integer")
    solver_type = _SOLVERS[args.solver]
    if args.max_matrix_mib is None:
        solver = solver_type()
    else:
        if solver_type is not DefaultSolver:
            parser.error("--max-matrix-mib requires the default solver")
        if args.max_matrix_mib < 1:
            parser.error("--max-matrix-mib must be a positive integer")
        solver = solver_type(max_matrix_bytes=args.max_matrix_mib * 2**20)
    try:
        data = sys.stdin.buffer.read() if args.deck == "-" else Path(args.deck).read_bytes()
        grid = read_grid(args.ground_table) if args.ground_table else None
        green = solver.read_green(args.green_file.read_bytes()) if args.green_file else None
        layout = report_layout(args.dialect, args.layout)
        start = process_time()
        program = parse_program(
            data, dialect=args.dialect, green=green, max_actions=args.max_actions
        )
        actions = solver.execute(program, ground_table=grid, subdivisions=args.subdivisions)
        with _diagnostics():
            write_outputs(
                program,
                actions,
                layout,
                calculation=_Calculation(solver=solver.name, subdivisions=args.subdivisions),
                output=args.output,
                artifact_dir=args.artifact_dir,
                stdout=sys.stdout.buffer if args.output is None else None,
                elapsed=process_time() - start,
            )
    except Unsupported as exc:
        print(f"antsolve: unsupported: {exc}", file=sys.stderr)
        return 3
    except (ValueError, ArithmeticError, OSError) as exc:
        print(f"antsolve: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
