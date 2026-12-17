"""Alternate result row format, measured against the pinned C++ library.

Only numeric rows for the voltage-source fixtures. Each tuple contains the
antenna input, structure current and pattern rows respectively. This format
has different widths, precision and trailing whitespace from listing.render.
"""

import numpy as np

from .listing import polarizations, solve_deck


def rows(r):
    tags = np.repeat([w.tag for w in r.job.wires], [w.n for w in r.job.wires])
    ports = []
    for (_, _, v), i in zip(r.job.sources, r.feeds, strict=True):
        current = r.current[i]
        numbers = [x for z in (v, current, v / current, current / v) for x in (z.real, z.imag)]
        numbers.append(0.5 * (v * current.conjugate()).real)
        ports.append(f"{tags[i]:4d}{i + 1:6d}" + "".join(f"{x:12.4E}" for x in numbers))
    currents = []
    for j, (tag, xyz, length, current) in enumerate(
        zip(tags, r.geometry.center, r.geometry.length, r.current, strict=True), 1
    ):
        currents.append(
            f"{j:6d}{tag:5d}"
            + "".join(f"{x:10.4f}" for x in xyz)
            + f"{length:10.5f}{current.real:12.4E}{current.imag:12.4E}"
            + f"{abs(current):12.4E}{np.angle(current, deg=True):9.3f} "
        )
    major, minor, total, axial, tilt, sense = polarizations(r.et, r.ep, r.pin)
    etmag, epmag = abs(r.et), abs(r.ep)
    etphase, epphase = np.angle(r.et, deg=True), np.angle(r.ep, deg=True)
    pattern = []
    for j in range(r.et.shape[1]):
        for i in range(r.et.shape[0]):
            k = i, j
            pattern.append(
                f"{3 * i:8.2f}{6 * j:10.2f}{major[k]:10.2f}{minor[k]:9.2f}{total[k]:9.2f}"
                f"{axial[k]:12.4f}{tilt[k]:10.2f} {sense[k]:6}"
                f"{etmag[k]:12.4E}{etphase[k]:10.2f}{epmag[k]:12.4E}{epphase[k]:10.2f}"
            )
    return ports, currents, pattern


def from_deck(text, style="free"):
    return rows(solve_deck(text, style))
