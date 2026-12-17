"""Batch replay of the supported NEC-2 wire subset using the study backend."""

import argparse
from pathlib import Path
import sys

from .program import DIALECTS
from .writer import render


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path, help="one complete NEC input file")
    parser.add_argument("--dialect", choices=DIALECTS, required=True)
    parser.add_argument("--backend", choices=("torch", "torch-op", "numpy"), default="torch")
    parser.add_argument(
        "--layout", choices=("nec2d", "nec81"), help="default follows the input format"
    )
    parser.add_argument("-o", "--output", type=Path, help="new listing file, otherwise stdout")
    args = parser.parse_args(argv)
    layout = args.layout or ("nec81" if args.dialect == "fixed81" else "nec2d")
    try:
        data = args.input.read_bytes()
        # Finish validation and rendering first. An unsupported later job
        # must not leave the appearance of a completed first one.
        listing = render(data, args.dialect, args.backend, layout).encode("ascii")
        if args.output:
            with args.output.open("xb") as stream:
                stream.write(listing)
        else:
            sys.stdout.buffer.write(listing)
    except (ValueError, ArithmeticError, OSError, RuntimeError, ImportError) as e:
        parser.exit(2, f"{type(e).__name__}: {e}\n")


if __name__ == "__main__":
    main()
