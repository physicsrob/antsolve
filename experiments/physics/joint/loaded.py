"""Finite dielectric response, repeated scattering and physical sensitivities."""

from argparse import ArgumentParser
from dataclasses import replace


from ..boundary import cube as panels
from ..plate import model as surface
from ..reflector import model
from ..volume.vie import Cube
from .air import Resolution
from .coupling import Metal, Volume, solve
from .evidence import complex_columns, save
from .interpolate import CENTER, SIDE, Region
from .power import radiation
from .transmission import Sampled, SampledBoundary

LOSSY = 1 - 0.2j  # contrast, epsilon_r = 2 - 0.2j


def measure(metal, block, *, kind, n, mode, contrast, study="anchor"):
    r = solve(metal, block)
    i0 = metal.current(metal.empty)
    frozen = -(metal.z0**2) * (i0 @ block.scatter(i0)[0])
    slope, x, y, z = block.gradients(r)
    values = complex_columns(
        Z0=metal.z0, Z=r.z, dZ=r.dz, frozen=frozen, dchi=slope, dx=x, dy=y, dz=z
    )
    return dict(
        case=study,
        metal=mode,
        method=kind,
        n=n,
        contrast=contrast,
        nu=len(metal.v),
        steps=r.iterations,
        change=r.change,
        residual=r.residual,
        reaction_error_ohm=abs(r.z - metal.z0 - r.dz),
        **values,
        **radiation(block, r),
    )


def volume_rows(m, region, field, counts, contrasts, *, study="anchor"):
    m0, m1 = Metal(m.bare()), Metal(m)
    for n in counts:
        body = Cube(n, SIDE, m.k)
        for tag, chi in contrasts.items():
            for mode, metal in (("bare", m0), ("plate", m1)):
                op = field[:, : len(metal.v)]
                b = Volume(body, region, op, chi)
                yield measure(metal, b, kind="volume", n=n, mode=mode, contrast=tag, study=study)


def volume():
    r = Resolution()
    region = Region(r.cheb)
    for tag, settings in (("anchor", r), ("metal", replace(r, wire=4, plate=20))):
        m = settings.assemble()
        field = model.electric(m, region.points, order=r.field)
        yield from volume_rows(
            m,
            region,
            field,
            [8, 16, 24, 32] if tag == "anchor" else [16],
            {"clear": 1.0, "loss": LOSSY},
            study=tag,
        )
        if tag == "anchor":
            yield from volume_rows(m, region, field, [4], {"air": 0.0})
            yield from volume_rows(m, region, field, [16], {"higher": 3 - 0.2j})
            region2 = Region(12)
            field2 = model.electric(m, region2.points, order=9)
            yield from volume_rows(m, region2, field2, [16], {"loss": LOSSY}, study="field")
            del field2
        del field


def boundary():
    r = Resolution()
    m = r.assemble()
    m0, m1 = Metal(m.bare()), Metal(m)
    # A fictitious interface in air is particularly sensitive to interpolation
    # of the two incident fields, which must satisfy both curl equations.
    region = Region(12)
    fields = model.fields(m, region.points, order=r.field)
    for n in (4, 6, 8):
        body = panels(CENTER, SIDE, n, m.k, order=10)
        contrasts = {"air": 0.0, "clear": 1.0, "loss": LOSSY}
        if n == 6:
            contrasts["higher"] = 3 - 0.2j
        s = [Sampled(body, tuple(f[:, : len(mi.v)] for f in fields), region) for mi in (m0, m1)]
        # Reuse one factorization for both excitations.
        for tag, chi in contrasts.items():
            for mode, metal, sampling in (("bare", m0, s[0]), ("plate", m1, s[1])):
                b = SampledBoundary(sampling, chi)
                yield measure(metal, b, kind="boundary", n=n, mode=mode, contrast=tag)
        del s, body, sampling, b


def conductor():
    """Project every block, then release the angular modes on the same mesh."""
    m = surface.assemble(level=2, around=12, plate=16, order=12)
    region = Region(10)
    f = surface.electric(m, region.points, order=7)
    body = Cube(16, SIDE, m.k)
    for which, orig in (("bare", m.bare()), ("plate", m)):
        b = Volume(body, region, f[:, : len(orig.v)], LOSSY)
        for angular, label in ((0, "mean"), (1, "first"), (None, "free")):
            metal = Metal(orig, modes=angular, around=12)
            yield measure(
                metal, b, kind="volume", n=body.n, mode=which, contrast="loss", study=label
            )
            del metal


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    jobs = {"volume": volume, "boundary": boundary, "conductor": conductor}
    parser.add_argument("name", choices=jobs)
    name = parser.parse_args().name
    results = []
    for row in jobs[name]():
        print(
            row["case"],
            row["metal"],
            row["n"],
            row["contrast"],
            "change / ohm",
            row["dZ_re"],
            row["dZ_im"],
            "imbalance",
            row["imbalance"],
            flush=True,
        )
        results.append(row)
    save(name + ".csv", results)
