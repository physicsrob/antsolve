"""Numeric NEC report sections for the documented, voltage-driven card subset."""

from dataclasses import dataclass

import numpy as np

from ..tensor.wire import ETA, Geometry, K, Plan
from .deck import legacy_port, parse


@dataclass
class Result:
    job: object
    geometry: object
    current: np.ndarray
    feeds: list
    et: np.ndarray
    ep: np.ndarray
    pin: float
    losses: float


def solve_deck(text, style="free", *, plan_factory=Plan):
    job = parse(text, style)
    p = plan_factory(job)
    g = p.geometry()
    _, _, _, abc = p.solve(g, order="legacy", tile=64)
    current = abc[0] + abc[2]
    pin = 0.5 * (p.voltage * current.conj()).real.sum()
    if pin <= 0:
        raise ValueError("Nonpositive accepted power prevents gain normalization")
    structure = 0.5 * (abs(current) ** 2 * p.model_loads(g).real).sum()
    nt = 61 if job.ground == -1 else 31
    # Write theta as the fast axis, exactly as the RP loop does.
    phi, theta = np.meshgrid(
        np.deg2rad(np.arange(60) * 6), np.deg2rad(np.arange(nt) * 3), indexing="ij"
    )
    field = []
    theta, phi = p.alg.arr(theta.ravel()), p.alg.arr(phi.ravel())
    for j in range(0, len(phi), 128):
        field.append(p.field(g, abc, theta[j : j + 128], phi[j : j + 128]))
    if p.alg.xp is not np:
        # The text writer is a host-side consumer of the completed simulation.
        def host(x):
            return x.detach().cpu().numpy()

        g = Geometry(*(host(x) for x in (g.center, g.direction, g.length, g.radius, g.wavelength)))
        current = host(current)
        field = [tuple(host(x) for x in pair) for pair in field]
        pin, structure = float(pin.detach()), float(structure.detach())
    et, ep = np.concatenate(field, axis=1).reshape(2, 60, nt)
    return Result(job, g, current, p.feeds, et.T, ep.T, pin, structure)


def fixed_decimal(value, places, leading_zero):
    number = format(value, f".{places}f")
    if leading_zero:
        return number.rjust(9)
    if number.startswith("-0."):
        number = "-" + number[2:]
    elif number.startswith("0."):
        number = number[1:]
    return number.rjust(9)


def current_row(seg, tag, center, length, current, *, leading_zero=False):
    xyz = "".join(fixed_decimal(u, 4, leading_zero) for u in center)
    phase = np.angle(current, deg=True)
    row = (
        f" {seg:5d}{tag:5d}{xyz}{fixed_decimal(length, 5, leading_zero)} "
        f"{current.real:12.4E}{current.imag:12.4E}{abs(current):12.4E}{phase:9.3f}"
    )
    if len(row) != 93:
        raise ValueError("Current row overflow")
    return row


def polarizations(et, ep, pin):
    # Eigenvalues of the real polarization ellipse covariance. The determinant
    # form of the smaller eigenvalue avoids loss of precision near linear.
    t, p = abs(et) ** 2, abs(ep) ** 2
    cross = et.conjugate() * ep
    total = t + p
    major = (total + np.hypot(t - p, 2 * cross.real)) / 2
    minor = cross.imag**2 / np.maximum(major, 1e-300)
    axial = np.sqrt(minor / np.maximum(major, 1e-300))
    tilt = np.rad2deg(np.arctan2(2 * cross.real, t - p)) / 2
    null = total < 1e-20
    sense = np.where(
        null, "", np.where(axial <= 1e-5, "LINEAR", np.where(cross.imag > 0, "LEFT", "RIGHT"))
    )

    def db(power):
        gain = K * power / (ETA * pin)
        return np.where(gain >= 1e-20, 10 * np.log10(np.maximum(gain, 1e-300)), -999.99)

    return db(major), db(minor), db(total), np.where(null, 0, axial), np.where(null, 0, tilt), sense


def lines(result, *, leading_zero=False):
    r = result
    tags = np.repeat([w.tag for w in r.job.wires], [w.n for w in r.job.wires])
    yield f"{'FREQUENCY=':>43}{r.job.f:12.5E} MHZ"
    yield f"{'WAVELENGTH=':>43}{r.geometry.wavelength:12.5E} METERS"
    yield ""
    yield " " * 42 + "- - - ANTENNA INPUT PARAMETERS - - -"
    yield "   TAG   SEG.    VOLTAGE (VOLTS)         CURRENT (AMPS)         IMPEDANCE (OHMS)        ADMITTANCE (MHOS)      POWER"
    yield "   NO.   NO.    REAL        IMAG.       REAL        IMAG.       REAL        IMAG.       REAL        IMAG.     (WATTS)"
    for (_, _, v), i in zip(r.job.sources, r.feeds, strict=True):
        yield legacy_port(tags[i], i + 1, v, r.current[i])
    yield ""
    yield " " * 29 + "- - - CURRENTS AND LOCATION - - -"
    yield " " * 33 + "DISTANCES IN WAVELENGTHS"
    yield "  SEG.  TAG    COORD. OF SEG. CENTER     SEG.            - - - CURRENT (AMPS) - - -"
    yield "  NO.   NO.     X        Y        Z      LENGTH     REAL        IMAG.       MAG.        PHASE"
    for i, (tag, xyz, leng, cur) in enumerate(
        zip(tags, r.geometry.center, r.geometry.length, r.current, strict=True), 1
    ):
        yield current_row(i, tag, xyz, leng, cur, leading_zero=leading_zero)
    yield ""
    yield " " * 40 + "- - - POWER BUDGET - - -"
    for title, power in (
        ("INPUT POWER", r.pin),
        ("RADIATED POWER", r.pin - r.losses),
        ("STRUCTURE LOSS", r.losses),
        ("NETWORK LOSS", 0.0),
    ):
        yield " " * 43 + f"{title:<14}={power:11.4E} WATTS"
    yield " " * 43 + f"EFFICIENCY    ={100 * (r.pin - r.losses) / r.pin:7.2f} PERCENT"
    yield ""
    yield " " * 48 + "- - - RADIATION PATTERNS - - -"
    yield "  - - ANGLES - -       - - POWER GAINS -       - - - POLARIZATION - - -    - - - E(THETA) - - -    - - - E(PHI) - - -"
    yield "  THETA     PHI        MAJOR   MINOR    TOTAL      AXIAL     TILT   SENSE     MAGNITUDE    PHASE      MAGNITUDE    PHASE"
    yield " DEGREES  DEGREES       DB      DB      DB        RATIO     DEG.              VOLTS/M    DEGREES      VOLTS/M    DEGREES"
    major, minor, total, axial, tilt, sense = polarizations(r.et, r.ep, r.pin)
    etmag, epmag = abs(r.et), abs(r.ep)
    etphase, epphase = np.angle(r.et, deg=True), np.angle(r.ep, deg=True)
    for j in range(r.et.shape[1]):
        for i in range(r.et.shape[0]):
            u = i, j
            line = (
                f" {3 * i:7.2f}{6 * j:9.2f}   {major[u]:8.2f}{minor[u]:8.2f}{total[u]:8.2f}"
                f"{axial[u]:11.5f}{tilt[u]:9.2f}  {sense[u]:6}"
                f"{etmag[u]:15.5E}{etphase[u]:9.2f}{epmag[u]:15.5E}{epphase[u]:9.2f}"
            )
            if len(line) != 120:
                raise ValueError("Pattern row overflow")
            yield line


def render(text, style="free", *, leading_zero=False, plan_factory=Plan):
    """Set leading_zero=True for GNU-style wire coordinates and lengths."""
    return (
        "\n".join(
            lines(solve_deck(text, style, plan_factory=plan_factory), leading_zero=leading_zero)
        )
        + "\n"
    )
