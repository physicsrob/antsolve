"""Same-input candidate comparisons with the reconstruction of January 1981."""

import csv
from dataclasses import dataclass
from pathlib import Path

from ..cases import Case, cases
from ..fortran.build import sha
from ..lineage import cards
from ..models import corpus
from ..surfaces import fixed, models

HERE = Path(__file__).resolve().parent
BASE = HERE.parent


@dataclass(frozen=True)
class Trial:
    case: Case
    source: str
    report: str = ""
    fingerprint: str = ""
    guard: str = ""


def rows(path):
    with (BASE / path).open(encoding="ascii", newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t" if path.endswith(".tsv") else ","))


def trials():
    """One fixed realization for each study ID. Reuse qualified historical runs by hash."""
    wire = {r["input_sha256"]: r for r in rows("historical/results.csv") if r["group"] != "order"}
    column = {(r["family"], r["name"]): r for r in rows("evidence/columns/comparison.csv")}
    public = {r["name"]: r for r in rows("surfaces/index.tsv")}
    patches = {r["name"]: r for r in rows("surfaces/fingerprints.tsv")}
    guide = {r["name"]: r for r in rows("printed/evidence/runs.tsv") if r["program"] == "nec"}
    original = {key: deck for key, _, _, deck, _ in cards.guides()}

    def history(c):
        r = wire.pop(sha(c.data))
        if r["case"] != c.name:
            raise ValueError("wrong wire case")
        if r["path"] == "guarded":
            return Trial(c, "guard", guard=r["reason"])
        path = f"historical/{r['group']}/{c.name}/printed/nec.stdout"
        return Trial(c, r["path"], path, r["printed_sha256"])

    for c in cases("fixed"):
        pin = column.pop((c.family, c.name))
        if sha(c.data) != pin["input_sha256"]:
            raise ValueError("fixed input changed")
        if c.family == "control":
            yield Trial(c, "control")
        else:
            yield history(c)
    for model in models():
        name = model["name"]
        pin = public.pop(name)
        data = original.get(name)
        if data is None:
            data = fixed((corpus.HERE / "free" / (name + ".nec")).read_bytes(), model)
        c = Case("public", name, data)
        if sha(data) != pin["input_sha256"]:
            raise ValueError("public input changed")
        if pin["study"] == "historical":
            yield history(c)
        elif pin["study"] == "guarded":
            yield Trial(c, "guard", guard=pin["reason"])
        elif pin["study"] == "paper_tables":
            p = guide[name]
            if p["input_sha256"] != sha(data):
                raise ValueError("guide input changed")
            yield Trial(
                c, "guide", f"printed-guide/runs/nec/{name}/nec.stdout", p["listing_sha256"]
            )
        elif pin["study"] == "surfaces":
            p = patches[name]
            if p["input_sha256"] != sha(data):
                raise ValueError("surface input changed")
            yield Trial(c, "public", f"surfaces/runs/{name}/nec/nec.stdout", p["nec"])
        else:
            raise ValueError("unknown public input group")
    if column or public or wire:
        raise ValueError("incomplete historical comparison")
