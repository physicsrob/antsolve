"""Test the cause and a candidate remedy for a close, rim-aligned translation."""

import numpy as np

from .reference import Cylinder, SIDE_M, _polar, _interval


def axial_change(model, gap_mm, order, step_mm=0.0, **options):
    """Tz from the two faces or the two finite slabs gained/lost in a move.

    A difference of shifted cube integrals cancels exactly over their common
    volume. The Gauss integrals on the remaining slabs stably evaluate the
    finite difference even for small displacements.
    """
    rmin = gap_mm / 1000 + model.dipole.radius_m
    radius, weights = _polar(rmin, rmin + SIDE_M, -0.015, 0.065, order)
    end = model.dipole.half_length_m
    if step_mm:
        t, w = _interval(-1, 1, 12)
        t *= step_mm / 1000
        w /= 2
    else:
        t, w = np.array([0.0]), np.array([1.0])
    z = np.r_[end - SIDE_M + t, end + t]
    er, ez = model.grid(radius, z, **options)
    return model.dipole.factor * (weights @ (er**2 + ez**2) @ np.r_[-w, w])


def row(label, model, count, gap, order=16, step=0, **options):
    value = axial_change(model, gap, order, step, **options)
    return dict(
        method=label,
        modes_or_cuts=count,
        gap_mm=gap,
        order=order,
        azimuth_count=options.get("ring_samples", 0),
        step_mm=step,
        Tz_ohm_m_real=value.real,
        Tz_ohm_m_imag=value.imag,
    )


def rim():
    from .wire import BareWire

    model = Cylinder(1024)
    gaps = (34, 10, 4, 2, 1)
    for gap in gaps:
        yield row("tube", model, 1024, gap)
        yield row("axis_emitter", model, 1024, gap, axial=True)
    for step in (1, 0.5, 0.25, 0.125, 0.0625, 0.03125, 0.015625):
        yield row("slabs", model, 1024, 1, step=step)

    for scale in (1, 2, 4, 8):
        model = BareWire(10 * scale, scale)
        count = 21 * scale
        for gap in gaps if scale == 4 else (1,):
            yield row("default", model, count, gap)
            yield row("default_ring", model, count, gap, ring_samples=32)
        if scale == 4:
            for samples in (8, 16, 64):
                yield row("default_ring", model, count, 1, ring_samples=samples)
            yield row("default_ring", model, count, 1, order=24, ring_samples=32)
