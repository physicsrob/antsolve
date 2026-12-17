"""Project an existing solution at the requested angles or spatial points."""

from dataclasses import fields as dataclass_fields
from dataclasses import replace

import numpy as np

from .kernels import NEC2, fields, mixed
from .kernels.arrays import host, snapshot
from .kernels.ground_wave import field as ground_wave_field
from .kernels.near import dx_curl
from .pattern import pattern
from .results import Observation


def _near(plan, system, abc, currents, points, kind, dialect):
    # The input profile determines NHFLD. Choosing another print layout
    # must not change a field that was already computed.
    magnetic = kind == "NH"
    curl = magnetic and plan.ground == 2 and dialect == "free"
    g = system.geometry
    if plan.n:
        e, h = fields(g, abc, points, plan=plan, dx_ground_h=curl, only="H" if magnetic else "E")
        values = h if magnetic else e
    else:
        if plan.ground != -1 and (points[:, 2] < 0).any():
            raise ValueError("near-field observation below ground")
        values = np.zeros_like(points, dtype=np.complex128)
    if system.surface is None:
        return values

    def patches(samples, magnetic=False):
        return host(mixed.near_field(plan, g, system.surface, currents, samples, magnetic=magnetic))

    extra = dx_curl(patches, points, g.wavelength) if curl else patches(points, magnetic)
    return values + extra


def observe(plan, system, abc, patch_currents, solution, grid, dialect, incident):
    geom = system.geometry
    # Sample exactly once, preserving historical clipping and accumulation.
    width = 2 if grid.kind == "RP" and grid.mode != 1 else 3
    points = np.fromiter(grid.samples(), dtype=(np.float64, width))
    values = np.empty(points.shape, dtype=np.complex128)
    for start in range(0, len(points), 128):
        part = points[start : start + 128]
        target = values[start : start + len(part)]
        if grid.kind == "RP" and grid.mode == 1:
            rho, phi, z = plan.alg.arr(part).T
            field = ground_wave_field(plan, geom, abc, rho, phi * NEC2.radians_per_degree, z)
            target[:] = np.stack(tuple(map(host, field)), axis=1)
        elif grid.kind == "RP":
            theta, phi = plan.alg.arr(part * NEC2.radians_per_degree).T
            et, ep = plan.field(geom, abc, theta, phi, mode=grid.mode, cliff=grid.cliff)
            if system.surface is not None:
                pt, pp = mixed.field(plan, geom, system.surface, patch_currents, theta, phi)
                et, ep = et + pt, ep + pp
            target[:] = np.stack((host(et), host(ep)), axis=1)
        else:
            target[:] = _near(plan, system, abc, patch_currents, part, grid.kind, dialect)
    if not np.isfinite(values).all():
        raise ArithmeticError(f"nonfinite {grid.kind} result")
    data = None
    if grid.kind == "RP" and grid.mode != 1:
        data = pattern(
            grid,
            points,
            values,
            solution.accepted,
            float(geom.wavelength),
            incident=incident,
            radiated=solution.radiated,
        )
        data = replace(
            data,
            **{
                field.name: snapshot(value)
                for field in dataclass_fields(data)
                if isinstance(value := getattr(data, field.name), np.ndarray)
            },
        )
    return Observation(grid, snapshot(points), snapshot(values), data)
