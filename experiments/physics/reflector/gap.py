"""Move a sheet closer while holding both meshes fixed. Vary only mutual quadrature."""

from argparse import ArgumentParser
from pathlib import Path

from .model import assemble
from .study import _write, measure, relative, spacing


def probe():
    rows = []
    for mm in (150, 75, 35, 15):
        records = []
        for q in (6, 10, 14):
            m = assemble(plate=8, separation=mm * 1e-3, mutual_order=q)
            metrics, _ = measure(m)
            slope = spacing(m, False, q)
            records.append(
                (
                    q,
                    m.Z[: m.nwire, m.nwire :],
                    complex(metrics["r_ohm"], metrics["x_ohm"]),
                    slope,
                    metrics["error"],
                )
            )
        _, c_ref, z_ref, d_ref, _ = records[-1]
        for q, c, z, d, error in records:
            rows.append(
                dict(
                    gap_mm=mm,
                    order=q,
                    r_ohm=z.real,
                    x_ohm=z.imag,
                    dR_dgap_ohm_m=d.real,
                    dX_dgap_ohm_m=d.imag,
                    error=error,
                    mutual_change=relative(c - c_ref, c_ref),
                    port_change=abs(z / z_ref - 1),
                    derivative_change=abs(d / d_ref - 1),
                )
            )
    return rows


def refine(focus):
    """Is the sign of the tightly spaced reactance slope a mesh effect?"""
    rows = []
    grids = ((12, True), (16, True), (24, True)) if focus else ((16, True), (16, False), (24, True))
    for n, graded in grids:
        for mm in (15,) if focus else (35, 15):
            m = assemble(plate=n, graded=graded, separation=mm * 1e-3, mutual_order=10, focus=focus)
            metrics, _ = measure(m)
            d = spacing(m, False, 10)
            rows.append(
                dict(
                    gap_mm=mm,
                    cells=n,
                    graded=int(graded),
                    order=10,
                    r_ohm=metrics["r_ohm"],
                    x_ohm=metrics["x_ohm"],
                    dR_dgap_ohm_m=d.real,
                    dX_dgap_ohm_m=d.imag,
                    error=metrics["error"],
                )
            )
    return rows


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", type=Path, required=True)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--focus", action="store_true", help="concentrate rows under the dipole")
    mode.add_argument("--refine", action="store_true", help="vary the mesh at fixed quadrature")
    args = parser.parse_args()
    args.write.mkdir(parents=True, exist_ok=True)
    if args.focus:
        _write(args.write / "gap-focus.csv", refine(True))
    elif args.refine:
        _write(args.write / "gap-mesh.csv", refine(False))
    else:
        _write(args.write / "gap.csv", probe())
