"""Account for every requested external product independently of the solver."""

from .. import plot_reports

_PLOTS = frozenset(f"public/funet-{name}" for name in ("auerbach", "ra10", "ra20", "ra20x4"))
_GREEN = {"fixed": "fort.20", "free": "NGF2D.NEC"}


def load(study, case):
    """Only authenticated external products belonging to this inventory run."""
    if case.model == "public/guide10":
        from .. import green_reports

        return green_reports.load_public(study, case.model, case.profile)
    if case.profile == "free" and case.model in _PLOTS:
        return {"PLTDAT.NEC": plot_reports.load_public(study, case.model)}
    return {}


def required(ref, deck):
    """Infer native output names even if both captures omitted the same file."""
    outputs = set()
    free = ref.layout[4] == " " * 33 + "*" * 45
    if any(code == "WG" for _, _, code, *_ in ref.controls):
        outputs.add(_GREEN["free" if free else "fixed"])
    if any(code == "PL" for _, _, code, *_ in ref.controls):
        if not free:
            raise ValueError("PL requires the NEC2DX profile")
        outputs.add("PLTDAT.NEC")
    if free and deck is not None:
        jobs, plots = plot_reports._selectors(deck)
        if plots != [(j, flags) for j, _, code, flags, _ in ref.controls if code == "PL"]:
            raise ValueError("PL controls differ from the input")
        first = plots[0][0] if plots else len(jobs)
        if any(t.kind == "segment" and t.job <= first and jobs.get(t.job) for t in ref.tables):
            outputs.add("fort.8")
    return outputs


def check(ref, got, *, reference_text, candidate_text, deck):
    """Require identical sets, semantic matches for reviewed formats and bytes otherwise."""
    if ref.keys() != got.keys():
        raise ValueError(f"expected files {sorted(ref)}, received {sorted(got)}")
    readers = {"PLTDAT.NEC": plot_reports.compare, "fort.8": plot_reports.compare_geometry}
    if ref.keys() & set(_GREEN.values()):
        from .. import green_reports

        readers.update(dict.fromkeys(_GREEN.values(), green_reports.compare))
    for name, content in ref.items():
        if name in readers:
            readers[name](
                content,
                got[name],
                reference_text=reference_text,
                candidate_text=candidate_text,
                deck=deck,
            )
        elif content != got[name]:
            raise ValueError(f"{name} bytes differ")
