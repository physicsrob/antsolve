"""Real work of the raised drive inside a contour enclosing the passive seam."""

from argparse import ArgumentParser
from ctypes import c_double, c_int
from dataclasses import replace
from pathlib import Path

import numpy as np

from ...bends import rwg
from .model import Case, _kernel, mesh, solve
from .study import write


def work(c, m, response, order):
    """Negative scattered electric work in W, returning both terms separately."""
    if c.dipole or c.lift_mm or c.audit or c.rings % 2:
        raise ValueError("centered bond with symmetric assembly and an even ring count required")
    # Hold the outer contour on the same polygon as we refine its interior.
    r = np.sqrt(c.radius_mm * 35 * (1 - (1 - 1 / c.half_width) ** 1.5))
    roof = (m.part == 0) & (np.linalg.norm(m.vertices[:, :, :2], axis=2).max(1) <= r / 1000 + 1e-12)
    tube = (m.part == 1) & (m.vertices[:, :, 2].max(1) <= 0.1075 + 1e-12)
    inside = np.repeat(roof | tube, 3)
    cut = np.flatnonzero(m.inc[inside].sum(0).A1)
    rows = np.flatnonzero(inside & np.isin(abs(m.labels.ravel()), 1 + cut)).astype(np.int32)
    assert len(rows) * len(m.copies) == 2 * c.sides
    assert not m.drive[roof | tube, 1].any()

    def buf(t):
        return np.ctypeslib.ndpointer(dtype=t, flags="C_CONTIGUOUS")

    fn = _kernel().contour
    real, complex_ = buf(np.float64), buf(np.complex128)
    fn.argtypes = [
        c_int,
        c_int,
        real,
        c_double,
        c_int,
        real,
        c_int,
        real,
        c_int,
        real,
        c_int,
        buf(np.int32),
        complex_,
        complex_,
    ]
    fn.restype = None
    xyz = np.ascontiguousarray(m.vertices[None] @ m.images[:, None])
    q, smooth = rwg._rule(c.order), rwg._smooth(c.degree)
    t, w = np.polynomial.legendre.leggauss(order)
    u = (1 + t) / 2
    line = np.column_stack((u * u * (3 - 2 * u), w * 3 * u * (1 - u)))
    terms = np.zeros(2, complex)
    fn(
        len(m.vertices),
        len(xyz),
        xyz,
        c.k,
        len(q),
        q,
        len(smooth),
        smooth,
        len(line),
        line,
        len(rows),
        rows,
        m.inc @ response,
        terms,
    )
    return r, terms * len(m.copies) * 0.5j * rwg.ETA / (4 * np.pi * c.k)


def local(name, c):
    m = mesh(c)
    y, x = solve(c, m)
    r, terms = work(c, m, x[:, 1], 12)
    _, check = work(c, m, x[:, 1], 20)
    accepted = 0.5 * y[1, 1].real
    return dict(
        case=name,
        axial=c.axial,
        rings=c.rings,
        sides=c.sides,
        width=2 * c.half_width,
        height=c.height,
        order=c.order,
        degree=c.degree,
        contour_mm=r,
        accepted_mW=1e3 * accepted,
        weak_uW=1e6 * terms[0].real,
        boundary_uW=1e6 * terms[1].real,
        flux_uW=1e6 * terms.sum().real,
        relative=terms.sum().real / accepted,
        line_delta=abs((terms - check).sum().real) / accepted,
    )


def cases():
    c = Case(3, 6, rings=4, axial=16, order=10, degree=6)
    for i in (1, 2, 4):
        yield f"level{i}", replace(c, axial=16 * i, rings=4 * i)
    yield "order", replace(c, axial=32, rings=8, order=16)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    write(parser.parse_args().directory, "local", cases(), evaluate=local)
