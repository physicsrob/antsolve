"""Run the installed-order TEM control and checkpoint the nominal case."""

import json
from pathlib import Path

from .study import FREQUENCIES, sweep


if __name__ == "__main__":
    path = Path(__file__).with_name("default.json")
    record = json.loads(path.read_text()) if path.exists() else []
    for group in [FREQUENCIES[:1], FREQUENCIES[1:]]:
        missing = [f for f in group if not any(e["hz"] == f for e in record)]
        if missing:
            record.extend(sweep(12, frequencies=missing))
            path.write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
