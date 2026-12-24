"""Compare NEC2DX and the CPU Torch plan before formatting. Never install the diagnostic solver."""

import argparse
import csv
from pathlib import Path

import numpy as np
import torch

from compatibility import frequency
from compatibility.fortran.build import digest, sha
from compatibility.fortran.pilot import listing_hash
from compatibility.models.corpus import historical_free
from compatibility.program import parse_program
from compatibility.writer import archived_listing, render
from experiments.tensor.wire import ETA, K, Geometry

from .capture import HERE, compare_listings, compile_trace
from .stages import candidate, native, relative

CASES = (*frequency.CASES, "loaded", "thick_ek", "funet-monopole")
DX_FAR_FACTOR = 2 * 3.141592654 * 29.97922085
KH_CARD = b"KH 0 0 0 0 10.\n"


def inputs(name):
    if name not in CASES:
        raise ValueError("unreviewed trace input")
    if name.startswith("funet-"):
        data = historical_free(name)
    else:
        data = (frequency.ROOT / "benchmarks/models" / (name + ".nec")).read_bytes()
    (_, source_mhz, _), (label, mhz, deck), _ = frequency.trials(data)
    yield "original", data, source_mhz, data
    yield label, data, mhz, deck
    # Each further control starts at the same_lambda input pair.
    if name == "horizontal_g0":
        ratio = (ETA / K) / 59.96
        if deck.count(b"0.005\n") != 1:
            raise ValueError("unexpected conductivity")
        for label, factor in (("same_soil", ratio), ("reverse_soil", 1 / ratio)):
            token = format(0.005 * factor, ".15g").encode()
            yield label, data, mhz, deck.replace(b"0.005\n", token + b"\n")
    if name.startswith("funet-"):

        def extend(d):
            if d.count(b"\nEX ") != 1:
                raise ValueError("expected one gap source")
            return d.replace(b"\nEX ", b"\n" + KH_CARD + b"EX ")

        yield "kh10", extend(data), mhz, extend(deck)


def stages(t, f):
    g = t.geometry
    h = f.geometry

    def error(name):
        a, b = getattr(t, name), getattr(f, name)
        return relative(a - b, b)

    return dict(
        n=len(t.x),
        directions=len(t.field),
        lambda_ppm=1e6 * (g.wavelength.item() / h.wavelength - 1),
        position_rel=relative(g.center - h.center, h.center),
        length_rel=relative(g.length - h.length, h.length),
        radius_rel=relative(g.radius - h.radius, h.radius),
        direction_rel=relative(g.direction - h.direction, h.direction),
        soil_loss_rel=abs(t.soil.imag / f.soil.imag - 1) if f.soil is not None else "",
        kernel_rel=error("interactions"),
        basis_rel=error("fill_basis"),
        load_rel=error("load") if np.any(f.load) else "",
        matrix_rel=error("matrix"),
        rhs_rel=error("rhs"),
        x_rel=error("x"),
        ABC_rel=error("abc"),
        I_rel=error("currents"),
        torch_R=repr(float(t.z.real)),
        torch_X=repr(float(t.z.imag)),
        dx_R=repr(float(f.z.real)),
        dx_X=repr(float(f.z.imag)),
        abs_dZ_ohm=abs(t.z - f.z),
        rE_rel=error("field"),
    )


def controls(p, t, f):
    (feed,) = p.feeds
    v = p.voltage[feed].item()
    check_t = t.verify(feed, v)
    check_f = f.verify(feed, v)

    # Compare LU/solve on identical arrays first. Substitute the operator,
    # then the drive. These are vector differences along one path.
    def solve(m):
        return torch.linalg.solve(torch.from_numpy(m), torch.from_numpy(f.rhs[:, None]))[
            :, 0
        ].numpy()

    x_native = solve(f.matrix)
    x_matrix = solve(t.matrix)
    # The center current map is wavelength times the constant and cosine
    # coefficients. Keep x fixed when isolating the basis contribution.
    dt = t.current_basis[0] + t.current_basis[2]
    df = f.current_basis[0] + f.current_basis[2]
    i_basis = t.geometry.wavelength * ((dt - df) @ f.x)
    i_x = t.geometry.wavelength * (dt @ (t.x - f.x))
    # Compare only the projection with the native solution held fixed.
    geom = f.geometry
    g = Geometry(
        *(
            torch.as_tensor(x, dtype=torch.float64)
            for x in (geom.center, geom.direction, geom.length, geom.radius, geom.wavelength)
        )
    )
    common = np.column_stack(
        [
            y.numpy()
            for y in p.field(g, tuple(map(torch.from_numpy, f.abc)), *torch.from_numpy(f.radians.T))
        ]
    )
    scaled = common * (DX_FAR_FACTOR / (ETA / 2))
    return dict(
        cond_dx=np.linalg.cond(f.matrix),
        backward_dx=check_f["solve"],
        backward_torch=check_t["solve"],
        max_check=max(*check_t.values(), *check_f.values()),
        TRIO_TBF_rel=relative(f.fill_basis - f.current_basis, f.current_basis),
        x_solve_rel=relative(x_native - f.x, f.x),
        x_matrix_rel=relative(x_matrix - x_native, f.x),
        x_rhs_rel=relative(t.x - x_matrix, f.x),
        I_basis_rel=relative(i_basis, f.currents),
        I_x_rel=relative(i_x, f.currents),
        rE_common_rel=relative(common - f.field, f.field),
        rE_scaled_rel=relative(scaled - f.field, f.field),
    )


def cutoff(t, f, kh):
    """Only the free-space FUNET Yagi. Include the observation wire radius in R."""

    def distances(g):
        d = g.center[:, None, :] - g.center[None, :, :]
        return np.sqrt((d * d).sum(-1) + g.radius[:, None] ** 2)

    radius = distances(f.geometry)
    far = radius >= kh
    if not np.array_equal(far, distances(t.geometry) >= kh):
        raise ValueError("the KH classification changed")
    a, b = t.interactions[:, far], f.interactions[:, far]
    return dict(
        kh=kh,
        inner=int((~far).sum()),
        outer=int(far.sum()),
        inner_rel=relative((t.interactions - f.interactions)[:, ~far], f.interactions[:, ~far]),
        outer_rel=relative(a - b, b) if far.any() else "",
        outer_scaled_rel=relative(a * (376.73 / ETA) - b, b) if far.any() else "",
        nearest_boundary=float(np.min(abs(radius - kh))),
    )


def evidence(build, output):
    diagnostic = output / "diagnostic"
    compile_trace(build, diagnostic)
    tables = {key: [] for key in ("stages", "controls", "cutoff", "runs")}
    for name in CASES:
        previous = None
        for trial, data, mhz, deck in inputs(name):
            d = output / name / trial
            dx_hash = compare_listings(build, diagnostic, d, deck)
            if previous != data:
                program = parse_program(data, "free")
                p, t = candidate(program)
                report = archived_listing(render(data, "free", "torch"))
                previous = data
            (event,) = program.executions
            (d / "torch.nec").write_bytes(data)
            (d / "torch.out").write_text(report, encoding="ascii")
            np.savez(
                d / "torch.npz",
                **vars(t.geometry),
                **{k: v for k, v in vars(t).items() if k != "geometry" and v is not None},
            )
            trace = d / "trace"
            f = native(trace, event, float(mhz))
            hashes = [(path.name, digest(path)) for path in sorted(trace.glob("fort.*"))]
            key = dict(name=name, trial=trial)
            tables["runs"].append(
                dict(
                    **key,
                    torch_MHz=p.m.f,
                    dx_MHz=mhz,
                    torch_input=sha(data),
                    dx_input=sha(deck),
                    torch_untimed=listing_hash(report),
                    dx_untimed=dx_hash,
                    torch_arrays=digest(d / "torch.npz"),
                    dx_arrays=sha("".join(f"{k} {h}\n" for k, h in hashes).encode("ascii")),
                )
            )
            tables["stages"].append({**key, **stages(t, f)})
            tables["controls"].append({**key, **controls(p, t, f)})
            if name == "funet-yagi":
                tables["cutoff"].append({**key, **cutoff(t, f, event.kh)})
    return tables


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--build", type=Path, default=Path(".build/reference"))
    parser.add_argument("--output", type=Path, required=True, help="fresh run directory")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    args.output.mkdir(parents=True)
    torch.set_num_threads(1)
    tables = evidence(args.build, args.output)
    files = [Path("diagnostic/build.json")]
    for key, rows in tables.items():
        path = Path(key + ".tsv")
        files.append(path)
        with (args.output / path).open("w", encoding="ascii", newline="") as stream:
            w = csv.DictWriter(
                stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
            )
            w.writeheader()
            for row in rows:
                w.writerow(
                    {k: format(v, ".10g") if isinstance(v, float) else v for k, v in row.items()}
                )
    if args.check:
        for path in files:
            if (args.output / path).read_bytes() != (HERE / path.name).read_bytes():
                raise ValueError(f"trace comparison changed, inspect {args.output / path}")
    print(
        f"{len(CASES)} original decks and {len(tables['runs'])-len(CASES)} separate controls. "
        "All instrumented listings matched their uninstrumented counterparts excluding timing."
    )


if __name__ == "__main__":
    main()
