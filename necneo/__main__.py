"""File adapter for the NEC-2 simulation backend."""

import argparse
from contextlib import ExitStack, suppress
import os
from pathlib import Path
import sys
from tempfile import NamedTemporaryFile

from . import Unsupported, read_green, read_grid, simulate
from .program import DIALECTS
from .writer import LAYOUTS


def _publish(files):
    """Stage all output before publishing any names. Never replace a path."""
    with ExitStack() as stack:
        ready = []
        for path, data in files:
            scratch = stack.enter_context(NamedTemporaryFile(dir=path.parent))
            scratch.write(data)
            scratch.flush()
            ready.append((scratch.name, path))
        published = []
        try:
            for source, path in ready:
                os.link(source, path)
                published.append((source, path))
        except OSError:
            # A later collision can include a repeated destination in this
            # same batch. Only remove hard links to the staged files.
            for source, path in reversed(published):
                with suppress(OSError):
                    if os.path.samestat(os.stat(source), path.lstat()):
                        path.unlink()
            raise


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
        run = simulate(data, dialect=args.dialect, layout=args.layout, ground_table=grid, green=green)
        report = run.listing.encode("ascii")
        base = args.artifact_dir or (args.output.parent if args.output else Path.cwd())
        files = [(base / name, content) for name, content in run.artifacts.items()]
        if args.output is not None:
            files.append((args.output, report))
        _publish(files)
        if args.output is None:
            sys.stdout.buffer.write(report)
    except Unsupported as exc:
        print(f"nec-neo: unsupported: {exc}", file=sys.stderr)
        return 3
    except (ValueError, ArithmeticError, OSError) as exc:
        print(f"nec-neo: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
