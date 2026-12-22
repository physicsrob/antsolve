"""Optional GN 2 diagnostics. Requires both native builds and a local study replay."""

import argparse
import csv
from dataclasses import replace
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

import numpy as np
import torch

from compatibility.acceptance.inventory import fixtures, PROFILES
from compatibility.fortran import driver
from compatibility.fortran.build import digest
from compatibility.fortran.pilot import listing_hash
from compatibility.historical import replay
from compatibility.intermediates.stages import native, relative
from compatibility.reports import read_report
from experiments.reference.deck import fixed, free
from experiments.reference.models import corpus, Model, Wire
from antsolve import parse_program
from antsolve.compat import simulate
from antsolve.kernels import Plan
from antsolve.kernels.somnec import read_grid
from tests.test_ground_kernel import oblique
from tests.test_kernels_variants import builds


def variants():
    """Supplement the public dipole controls with oblique and bent wires."""
    pair = oblique()
    tilted = Model(pair.wires, pair.sources, pair.f, 2, ek=True)
    thin = replace(tilted, wires=tuple(replace(w, radius=0.001) for w in pair.wires), ek=False)
    first, second = thin.wires
    switch = (
        Wire(1, 11, (-0.19, -0.14, 0.469), (0.17, 0.13, 0.51)),
        Wire(2, 9, (-0.16, 0.28, 0.495), (0.19, 0.34, 0.49)),
    )
    return {
        "manual3_g2": replace(dict(corpus())["manual3_g0"], ground=2),
        "tilted_ek": tilted,
        "offaxis": replace(
            thin,
            wires=(
                replace(first, a=(-0.19, -0.14, 0.08), b=(0.17, 0.13, 0.29)),
                replace(second, a=(-0.16, 0.28, 0.15), b=(0.19, 0.34, 0.41)),
            ),
        ),
        "bent_ek": replace(
            tilted,
            wires=(
                Wire(1, 7, (-0.16, -0.1, 0.2), (0, 0, 0.35), 0.004),
                Wire(2, 7, (0, 0, 0.35), (0.16, 0.15, 0.2), 0.004),
            ),
            sources=((1, 4, 1.0),),
        ),
        "vertical_ek": replace(
            tilted,
            wires=(
                Wire(1, 13, (0.01, 0.02, 0.1), (0.01, 0.02, 0.6), 0.002),
                Wire(2, 7, (0.55, 0.14, 0.1), (0.59, 0.16, 0.48), 0.002),
            ),
            sources=((1, 7, 1.0),),
        ),
        "high": replace(
            thin,
            wires=(
                Wire(1, 11, (-0.2, -0.12, 0.65), (0.17, 0.14, 0.81)),
                Wire(2, 9, (-0.16, 1.4, 0.9), (0.19, 1.18, 0.75)),
            ),
        ),
        "low": replace(
            thin, wires=(Wire(1, 9, (-0.24, 0, 0.012), (0.24, 0, 0.012)),), sources=((1, 5, 1.0),)
        ),
        "switch": replace(thin, wires=switch),
        "salt_ek": replace(tilted, soil=(80.0, 5.0)),
        "dry": replace(thin, soil=(4.0, 0.0001)),
        "wet": replace(tilted, ek=False, soil=(26.0, 0.015)),
        "water": replace(thin, wires=switch, soil=(80.0, 0.001)),
    }


def probes(profile, runs):
    for case in fixtures(profile=profile):
        if case.guard or not case.model.endswith(("_g2", "reflector_soil")):
            continue
        deck, _ = case.load(runs)
        yield case.model, deck, case.listing_sha256, False

    models = variants()
    for name, model in models.items():
        yield name, model.deck(name, profile).encode("ascii"), None, False

    # The same eight off-axis points for each NE and NH block. Additional
    # single-point jobs exercise the GXX radius interchange beyond a wire.
    grid = (2, 2, 2, 0.16, -0.21, 0.19, 1.0, 0.15, 0.6)
    near = {}
    for ground in (-1, 0, 1, 2):
        for ek in (False, True):
            pair = replace(models["tilted_ek"], ground=ground, ek=ek)
            near[f"pair_g{ground}_{int(ek)}"] = pair, grid
        wire = Wire(1, 11, (0, 0, 0.21), (0, 0, 0.71), 0.009)
        inner = Model((wire,), ((1, 6, 1.0),), 299.8, ground, ek=True)
        near[f"inner_g{ground}"] = inner, (1, 1, 1, 0.003, 0.001, 0.73, 0, 0, 0)
    for name in ("manual3_g2", "bent_ek", "high", "offaxis", "salt_ek", "dry", "low"):
        near[name] = models[name], grid
    near["horizontal_g2"] = dict(corpus())["horizontal_g2"], grid
    render = fixed if profile == "fixed" else free
    for name, (model, samples) in near.items():
        cards = [card for card in model.cards() if card[0] not in ("RP", "EN")]
        cards.extend([("NE", 0, *samples), ("NH", 0, *samples), ("EN",)])
        text = "\n".join([f"CM {name}", "CE", *map(render, cards)]) + "\n"
        yield name, text.encode("ascii"), None, True


def near_checks(deck, dialect, report):
    tables = [t for t in read_report(report).tables if t.kind in ("NE", "NH")]
    observations = [o for r in simulate(deck, dialect=dialect).results for o in r.observations]
    if [t.kind for t in tables] != ["NE", "NH"]:
        raise ValueError("missing native near-field tables")
    metrics = {}
    for obs, t in zip(observations, tables, strict=True):
        rows = np.asarray(t.rows)
        if obs.grid.kind != t.kind or not np.allclose(obs.points, rows[:, :3], rtol=0, atol=1e-12):
            raise ValueError("near-field point or table order")
        reference = rows[:, 3:9:2] * np.exp(1j * np.deg2rad(rows[:, 4:9:2]))
        metrics[t.kind + "_rel"] = relative(obs.values - reference, reference)
        # Phases of components at numerical zero are not significant.
        use = abs(reference) > 1e-8 * abs(reference).max()
        np.testing.assert_allclose(abs(obs.values[use]), abs(reference[use]), rtol=5e-5, atol=0)
        phase = np.angle(obs.values[use] * reference[use].conjugate(), deg=True)
        np.testing.assert_allclose(phase, 0, rtol=0, atol=0.00501)
    return dict(points=len(rows), **metrics)


def wire_checks(deck, dialect, trace, grid):
    (event,) = parse_program(deck, dialect=dialect).executions
    ref = native(trace, event, event.model.f)
    ref.verify(event.feeds[0][1] - 1, event.model.sources[0][2])

    # Isolate the wire interactions by supplying the native ground grid.
    p = Plan(event.model, kh=event.kh, ground_table=read_grid(grid))
    g = p.geometry()
    kernel = np.empty_like(ref.interactions)
    for start in range(0, p.n, 64):
        rows = slice(start, start + 64)
        kernel[:, rows] = torch.stack(p.interactions(g, rows)) + torch.stack(
            p.interactions(g, rows, image=True)
        )

    # Generate the grid internally for assembly, solution and RP.
    p = Plan(event.model, kh=event.kh)
    g = p.geometry()
    matrix, rhs, x, abc = p.solve(g)
    currents = (abc[0] + abc[2]).numpy()
    z = p.voltage[p.feeds[0]].item() / currents[p.feeds[0]]
    points = p.alg.arr(list(event.requests[0].samples())) * p.profile.radians_per_degree
    np.testing.assert_allclose(points.numpy(), ref.radians, rtol=0, atol=1e-14)
    field = torch.cat(
        [torch.stack(p.field(g, abc, *chunk.T), dim=-1) for chunk in points.split(128)]
    ).numpy()
    return dict(
        segments=p.n,
        points=len(points),
        kernel_rel=relative(kernel - ref.interactions, ref.interactions),
        matrix_rel=relative(matrix.numpy() - ref.matrix, ref.matrix),
        rhs_rel=relative(rhs.numpy() - ref.rhs, ref.rhs),
        x_rel=relative(x.numpy() - ref.x, ref.x),
        current_rel=relative(currents - ref.currents, ref.currents),
        rE_rel=relative(field - ref.field, ref.field),
        abs_dZ_ohm=abs(z - ref.z),
    )


def measure(base, runs):
    for profile in PROFILES:
        dialect = PROFILES[profile][0]
        printed = profile == "fixed"
        engine = "nec" if printed else "nec2dx"
        regular, diagnostic = builds(base, runs, engine)
        generator = "somnec" if printed else "somnec2d"
        pins = (
            Path(__file__).resolve().parents[1]
            / "compatibility"
            / ("printed" if printed else "fortran")
        )
        manifest = json.loads((pins / "build.json").read_text())
        if digest(regular / generator) != manifest["executables"][generator]["sha256"]:
            raise ValueError("unexpected SOMNEC executable")
        for name, deck, pin, near in probes(profile, runs):
            with TemporaryDirectory() as directory:
                folder = Path(directory) / "regular"
                if printed:
                    n, soil = replay.inspect(deck)
                    report = replay.run(
                        folder, regular / engine, deck, soil, n, regular / generator
                    ).text
                else:
                    report = driver.execute(regular, folder, driver.DX, deck, native_capacity=True)
                if (folder / (engine + ".stderr")).read_bytes() or (
                    pin and listing_hash(report) != pin
                ):
                    raise ValueError(f"unexpected native output for {name}")
                if near:
                    metrics = near_checks(deck, dialect, report)
                else:
                    trace = Path(directory) / "trace"
                    trace.mkdir()
                    (trace / "case.nec").write_bytes(deck)
                    grid = trace / ("fort.21" if printed else "SOM2D.NEC")
                    grid.write_bytes((folder / grid.name).read_bytes())
                    driver.invoke(
                        diagnostic / engine, deck if printed else driver.INPUT, trace, timeout=120
                    )
                    text = (trace / ("nec.stdout" if printed else "case.out")).read_text("ascii")
                    if (trace / (engine + ".stderr")).read_bytes() or listing_hash(
                        text
                    ) != listing_hash(report):
                        raise ValueError(f"diagnostics changed listing for {name}")
                    metrics = wire_checks(deck, dialect, trace, grid)
                yield dict(profile=profile, name=name, mode="near" if near else "wire", **metrics)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build"))
    parser.add_argument("--runs", type=Path, required=True)
    args = parser.parse_args()
    torch.set_num_threads(1)
    results = list(measure(args.build, args.runs))
    if len(results) != 86 or sum(row["mode"] == "wire" for row in results) != 46:
        raise ValueError("incomplete ground comparisons")
    keys = dict.fromkeys(k for row in results for k in row)
    writer = csv.DictWriter(sys.stdout, keys, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    writer.writerows(results)
    for row in results:
        for key, value in row.items():
            if key.endswith("_rel") or key == "abs_dZ_ohm":
                limit = 1e-4 if row["mode"] == "near" else 1e-6 if key == "abs_dZ_ohm" else 1e-8
                if not value < limit:
                    raise ValueError(f"{row['name']} {key} = {value}")
