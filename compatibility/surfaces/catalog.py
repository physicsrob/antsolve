"""Join existing direct historical vs NEC2DX evidence. Preflight only the gap."""

from collections import Counter
import csv

from compatibility.fortran.driver import Guarded
from compatibility.historical import replay as history
from compatibility.lineage import cards
from compatibility.models import corpus
from compatibility.paper_tables import paper
from compatibility.paper_tables.compare import JOBS

from . import ADDITIONS, HERE, fixed, inspect, models

COLUMNS = ("fields", "differences", "directions", "total_gain_diffs")


def prior():
    with (history.HERE / "results.csv").open(encoding="ascii", newline="") as file:
        for r in csv.DictReader(file):
            if r["group"] == "public":
                yield r["case"], (
                    "historical",
                    r["input_sha256"],
                    r["segments"] + "/0",
                    {k: int(r[k]) for k in COLUMNS},
                )

    def entries(path, program):
        return {
            r["name"]: (r["input_sha256"], r["segments_patches"])
            for r in corpus.table(HERE.parent / path)
            if r["program"] == program and r["name"] in JOBS
        }

    nec = entries("printed/evidence/runs.tsv", "nec")
    dx = entries("lineage/evidence/guides.tsv", "nec2dx-bz")
    reference = paper()
    diff = corpus.table(HERE.parent / "paper_tables/evidence/storage.tsv")
    for name, _, _, deck, _ in cards.guides():
        h, shape = nec[name]
        if dx[name] != nec[name] or h != corpus.sha(deck):
            raise ValueError("unaligned guide inputs")
        rows = [r for r in reference if r.example in JOBS[name]]
        delta = [r for r in diff if int(r["example"]) in JOBS[name]]
        yield name, (
            "paper_tables",
            h,
            shape,
            dict(
                fields=sum(len(r.values) for r in rows),
                differences=len(delta),
                directions=sum(r.kind == "pattern" for r in rows),
                total_gain_diffs=sum(r["field"] == "total_dB" for r in delta),
            ),
        )


def catalog():
    previous = dict(prior())
    runs = {r["name"]: r for r in corpus.table("evidence/runs.tsv") if r["variant"] == "dx"}
    todo = {}
    index = []
    for model in models():
        name = model["name"]
        old = runs.pop(name)
        shape = old["segments_patches"]
        if old["status"] != "complete" or old["input_sha256"] != model["free_sha256"]:
            raise ValueError("unexpected free-field reference")
        metrics = dict.fromkeys(COLUMNS, "-")
        reason = "-"
        if name in previous:
            study, h, geometry, metrics = previous.pop(name)
            if geometry != shape:
                raise ValueError("prior shape changed")
        else:
            deck = fixed((corpus.HERE / "free" / (name + ".nec")).read_bytes(), model)
            h = corpus.sha(deck)
            if name in ADDITIONS:
                plan = inspect(deck)
                counts = Counter(k for k, _ in plan.sections)
                if (
                    shape != f"{plan.n}/{plan.m}"
                    or model["jobs"] != "1"
                    or any(
                        counts[k] * len(plan.mhz) != int(old[col])
                        for k, col in (
                            ("pattern", "rp_tables"),
                            ("NE", "ne_tables"),
                            ("NH", "nh_tables"),
                        )
                    )
                ):
                    raise ValueError("plan disagrees with reference")
                study = "surfaces"
                todo[name] = (deck, plan)
            else:
                try:
                    inspect(deck)
                except Guarded as exc:
                    reason = str(exc)
                else:
                    raise ValueError("unaccounted executable model")
                study = "guarded"
        index.append(
            dict(
                name=name,
                jobs=model["jobs"],
                segments_patches=shape,
                study=study,
                input_sha256=h,
                **metrics,
                reason=reason,
            )
        )
    if previous or runs or set(todo) != ADDITIONS or len(index) != 39:
        raise ValueError("incomplete coverage")
    return index, todo
