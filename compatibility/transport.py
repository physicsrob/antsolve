"""Optional spelling diagnostic for wire records rejected by an archived parser.

The original inputs and their main results stay untouched. Only try decimal
abbreviations that retain all digits and are exactly equivalent, including the
sign of zero. Never change the antenna, segment count or the reference guard.
"""

import argparse
from decimal import Decimal
from pathlib import Path

from .cases import Case, cases
from .fortran.driver import DX, FREE, Guarded, prepare
from .program import _card
from .models.corpus import records, fingerprint
from .lineage.cards import fixed_records
from .study import _sha, measure, write_table

WIDTH_REASONS = {"token ends at column 80", "token exceeds 20-byte parser buffer"}


def delimited(deck):
    """Keep numeric spellings from audited explicit-decimal I3 wire records."""
    original = list(fixed_records(deck))
    result = []
    for line in deck.decode("ascii").splitlines():
        if line[:2] in ("CM", "CE"):
            result.append(line)
            continue
        n = 2 if line[:2] in ("GW", "GE") else 4
        cuts = [2, *range(5, 5 * n + 1, 5), *range(5 * n + 10, 81, 10)]
        fields = [line[a:b].strip() for a, b in zip(cuts, cuts[1:])]
        while fields and not fields[-1]:
            fields.pop()
        result.append(" ".join([line[:2], *(s or "0" for s in fields)]))
    trial = ("\n".join(result) + "\n").encode("ascii")
    if fingerprint(records(trial)) != fingerprint(original):
        raise ValueError("lost fixed numeric input")
    return trial


def abbreviate(deck):
    """Remove optional leading zeros only in the audited free-field GW fixtures."""
    lines = []
    for number, raw in enumerate(deck.decode("ascii").splitlines(keepends=True), 1):
        if not raw.startswith("GW "):
            lines.append(raw)
            continue
        if "," in raw or "!" in raw:
            raise ValueError("expected space-delimited fixture without inline comments")
        line = raw.rstrip("\r\n")
        fields = line.split()
        if len(fields) != 10:
            raise ValueError("expected two integers and seven reals")
        for k, old in enumerate(fields[3:], 3):
            new = old
            if old.startswith("0.") and len(old) > 2 and old[2].isdigit():
                new = old[1:]
            elif old.startswith("-0.") and len(old) > 3 and old[3].isdigit():
                new = "-" + old[2:]
            if Decimal(old).as_tuple() != Decimal(new).as_tuple():
                raise ValueError("changed decimal representation")
            fields[k] = new
        changed = " ".join(fields)
        before, after = (_card(number, s, "free") for s in (line, changed))
        if before.ints != after.ints or tuple(map(float.hex, before.reals)) != tuple(
            map(float.hex, after.reals)
        ):
            raise ValueError("changed numeric card content")
        lines.append(changed + raw[len(line) :])
    return "".join(lines).encode("ascii")


def trial(build, output):
    for profile in (DX, FREE):
        for case in cases("free"):
            try:
                prepare(case.data, profile)
            except Guarded as exc:
                reason = str(exc)
                if reason not in WIDTH_REASONS:
                    continue
            else:
                continue
            data = abbreviate(case.data)
            item = Case("spelling", case.name, data)
            row = measure(build, output, profile, item, "torch")
            row.update(
                original_sha256=_sha(case.data),
                adapted=data != case.data,
                original_guard=reason,
                trial_sha256=_sha(data),
            )
            yield row


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--build", type=Path, default=Path(".build/reference"))
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=False)
    rows = list(trial(args.build, args.out))
    write_table(rows, args.out / "comparison.csv")
    print(len(rows), "trials,", sum(r["reference"] == "completed" for r in rows), "completed")
    if any(
        r["reference"] == "error" or r["identity"] == "different" or r["candidate"] == "error"
        for r in rows
    ):
        raise SystemExit(1)


if __name__ == "__main__":
    main()
