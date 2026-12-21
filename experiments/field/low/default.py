"""Run just the 7.1 MHz TEM benchmark at the installed default order."""

import json
from pathlib import Path

from .study import sweep
from ..wall import control


if __name__ == "__main__":
    record = sweep(12, frequencies=[control.FREQ])
    Path(__file__).with_name("default.json").write_text(
        json.dumps(record, indent=2, allow_nan=False) + "\n"
    )
