"""Compare unrounded arrays from the recovered 1981 program and the existing CPU Torch plan."""

import argparse
from pathlib import Path

import numpy as np
import torch

from ..fortran.build import digest, sha
from ..fortran.pilot import listing_hash
from ..historical import replay as wire
from ..intermediates import replay as dx
from ..intermediates.stages import candidate, native, relative
from ..lineage.cards import fixed_records
from ..lineage.replay import write_tsv
from ..models.corpus import records, fingerprint
from ..printed_candidate import trials, rows
from ..program import parse_program
from ..writer import archived_listing, render
from . import alignment, capture

CASES = (*dx.CASES, "reflector_small", "udel-wire09")


def examples():
    """Start with the same 12 models as the ordinary DX comparison plus two disk controls."""
    pairs = {r["name"]: r for r in rows("printed_candidate/results.tsv") if r["name"] in CASES}
    if set(pairs) != set(CASES):
        raise ValueError("incomplete case inventory")
    prior = {r["name"]: r for r in rows("intermediates/runs.tsv") if r["trial"] == "original"}
    for trial in trials():
        c = trial.case
        if c.name not in CASES:
            continue
        pin = pairs.pop(c.name)
        if (pin["family"], pin["input_sha256"], pin["reference_hash"], pin["candidate"]) != (
            c.family,
            sha(c.data),
            trial.fingerprint,
            "completed",
        ):
            raise ValueError(f"unreviewed 1981 pair {c.name}")
        previous = prior.pop(c.name, None)
        if previous:
            _, free, _, _ = next(dx.inputs(c.name))
            if sha(free) != previous["dx_input"] or fingerprint(records(free)) != fingerprint(
                fixed_records(c.data)
            ):
                raise ValueError("DX and fixed records differ")
        yield c, pin, previous
    if pairs or prior:
        raise ValueError("missing case")


def array_hash(path, start=88):
    entries = sorted(f for f in path.glob("fort.*") if int(f.suffix[1:]) >= start)
    return sha("".join(f"{f.name} {digest(f)}\n" for f in entries).encode("ascii"))


def capacity(name, disk, memory):
    """Enter here only with identical primary systems and unrounded traces."""
    blocked, left = disk
    core, right = memory
    for field in (
        "matrix",
        "rhs",
        "fill_basis",
        "current_basis",
        "load",
        "interactions",
        "radians",
    ):
        if not np.array_equal(getattr(blocked, field), getattr(core, field)):
            raise ValueError(f"capacity changed {field}")
    if any(
        not np.array_equal(value, getattr(core.geometry, k))
        for k, value in vars(blocked.geometry).items()
    ):
        raise ValueError("capacity changed geometry")
    return dict(
        name=name,
        x_rel=relative(blocked.x - core.x, core.x),
        I_rel=relative(blocked.currents - core.currents, core.currents),
        abs_dZ_ohm=abs(blocked.z - core.z),
        rE_rel=relative(blocked.field - core.field, core.field),
        unequal_printed_fields=wire.compare(left, right)["different_fields"],
        **wire.radiation(left.decoded, right.decoded),
    )


def evidence(printed, build, output):
    diagnostic = output / "diagnostic"
    capture.compile_trace(printed, build, diagnostic)
    tables = {k: [] for k in ("runs", "stages", "controls", "storage", "capacity")}
    for c, pin, prior in examples():
        root = output / c.name
        root.mkdir()
        program = parse_program(c.data, "fixed-bz")
        plan, t = candidate(program)
        report = archived_listing(render(c.data, "fixed-bz", "torch", layout="nec1981"))
        if listing_hash(report) != pin["candidate_hash"]:
            raise ValueError(f"candidate report changed on {c.name}")
        (root / "torch.nec").write_bytes(c.data)
        (root / "torch.out").write_text(report, encoding="ascii")
        np.savez(
            root / "torch.npz",
            **vars(t.geometry),
            **{k: v for k, v in vars(t).items() if k != "geometry" and v is not None},
        )
        arrays = digest(root / "torch.npz")
        results = []
        layout = wire.blocks(plan.n)
        for name in capture.PROGRAMS if layout else ("nec",):
            path = root / name
            trace = path / "trace"
            normal = capture.observe(printed, path / "control", name, c)
            traced = capture.observe(diagnostic, trace, name, c)
            reference = listing_hash(normal.text)
            if reference != listing_hash(traced.text) or (
                name == "nec" and reference != pin["reference_hash"]
            ):
                raise ValueError(f"unexpected report for {name} on {c.name}")
            blocks = layout if name == "nec" else ()
            if blocks:
                for unit in wire.UNITS:
                    file = f"fort.{unit}"
                    if digest(path / "control" / file) != digest(trace / file):
                        raise ValueError(f"instrumentation changed {file}")
            aligned, ix = alignment.ordered(trace, plan.n, blocks)
            f = native(aligned, program.executions[0], plan.m.f)
            key = dict(name=c.name, program=name)
            seen = array_hash(aligned)
            tables["runs"].append(
                dict(
                    **key,
                    input_sha256=sha(c.data),
                    native_untimed=reference,
                    torch_untimed=pin["candidate_hash"],
                    raw_units=array_hash(trace, 11),
                    aligned_units=seen,
                    torch_arrays=arrays,
                    dx_native_equal=int(seen == prior["dx_arrays"]) if prior else "-",
                    dx_torch_equal=int(arrays == prior["torch_arrays"]) if prior else "-",
                )
            )
            for table, values in (
                ("stages", dx.stages(t, f)),
                ("controls", dx.controls(plan, t, f)),
            ):
                tables[table].append(
                    {**key, **{k.replace("dx", "nec"): v for k, v in values.items()}}
                )
            tables["storage"].append(
                dict(
                    **key,
                    blocks=" ".join(map(str, blocks)) or "-",
                    **alignment.branches(trace / "fort.87", ix, plan, f, t),
                    **alignment.factors(trace, f.matrix, bool(blocks)),
                )
            )
            results.append((f, normal))
        if layout:
            tables["capacity"].append(capacity(c.name, *results))
    return tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--printed", type=Path, default=Path(".build/printed"))
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    torch.set_num_threads(1)
    tables = evidence(args.printed, args.build, args.output)
    files = [args.output / "diagnostic/build.json"]
    for key, measurements in tables.items():
        files.append(args.output / (key + ".tsv"))
        write_tsv(
            files[-1],
            [
                {k: format(v, ".10g") if isinstance(v, float) else v for k, v in row.items()}
                for row in measurements
            ],
        )
    if args.check:
        for file in files:
            if file.read_bytes() != (capture.HERE / file.name).read_bytes():
                raise ValueError(f"trace comparison changed, inspect {file}")
    print(
        f"{len(CASES)} fixed inputs, {len(tables['capacity'])} memory controls. "
        "All instrumented listings preserved after excluding timing."
    )


if __name__ == "__main__":
    main()
