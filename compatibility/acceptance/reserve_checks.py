"""Conservative static review of the reference profiles for pinned public decks.

This module accepts decoded records from a reviewed archive. A successful
check says nothing about the safety of arbitrary, untrusted NEC input.
"""

from dataclasses import dataclass
from decimal import Decimal
import math

from .reserve_cards import GEOMETRY, Inapplicable, calculation
from .reserve_geometry import dimensions

CONTROLS = frozenset("GN GD LD EX TL NT FR NE NH RP PT PQ KH EK XQ EN".split())
LIMIT = {"fixed": 300, "free": 5000}


@dataclass(frozen=True)
class Screen:
    reasons: tuple[str, ...]
    ground: dict[str, str] | None
    sizes: dict[str, int]


def _frequency(controls):
    """Inspect the jobs actually triggered, keeping declarations in file order."""
    issues = set()
    setup = None
    freq = end = Decimal("299.8")
    count = 1
    soil = None
    normal = False
    pending = requests = samples = triggers = 0
    for c in controls:
        key, i, f = c.code, c.ints, c.reals
        if key == "FR":
            freq = f[0]
            count = i[1] or 1
            if count < 1 or i[0] not in (0, 1):
                issues.add("invalid historical frequency schedule")
                continue
            if i[0] == 0:
                end = freq + (count - 1) * f[1]
            elif f[1] > 0:
                try:
                    end = freq * f[1] ** (count - 1)
                except ArithmeticError:
                    issues.add("frequency overflow")
                    continue
            else:
                issues.add("invalid multiplicative frequency step")
                continue
            if min(freq, end) <= 0 or not math.isfinite(float(max(freq, end))):
                issues.add("frequency outside native range")
        elif key == "EX":
            normal = bool(i[3] % 10) and i[0] in (0, 5)
        elif key == "GN":
            soil = f[:2] if i[0] == 2 else None
            if soil and i[1]:
                issues.add("GN 2 incompatible with radial screen")
        elif key in ("NE", "NH", "RP", "XQ"):
            if key in ("NE", "NH"):
                pending = math.prod(i[1:])
                if min(i[1:]) < 0:
                    issues.add("negative near-field count")
                if count != 1:
                    continue
            triggers += 1
            samples += count
            requests += count * pending
            pending = 0
            if key == "RP":
                if min(i[1:3]) < 0 or not 0 <= i[3] // 100 % 10 <= 5:
                    issues.add("invalid radiation count or normalization selector")
                requests += count * (i[1] or 1) * (i[2] or 1)
            elif key == "XQ" and i[0]:
                requests += count * 182
            if normal and count > 40:
                issues.add("normalized sweep would read beyond FNORM(200)")
            if soil:
                eps, sigma = soil
                if min(eps, sigma, freq, end) <= 0:
                    issues.add("requires a separately audited Sommerfeld table")
                else:
                    # MAIN reads a single grid. At each frequency it demands
                    # |(EPSCF-EPSC)/EPSC| < 1e-3. For a monotone positive
                    # sweep, compatibility with the first table is tightest
                    # at the last frequency.
                    medium = {"eps": str(eps), "sigma": str(sigma), "mhz": str(freq)}
                    if setup and setup != medium:
                        issues.add("more than one Sommerfeld table requested")
                    setup = medium
                    k = Decimal("299.8") * Decimal("59.96") * sigma
                    distance = abs(k / freq - k / end)
                    start_limit = Decimal("0.001") * (eps**2 + (k / freq) ** 2).sqrt()
                    end_limit = Decimal("0.001") * (eps**2 + (k / end) ** 2).sqrt()
                    if distance >= start_limit + end_limit:
                        issues.add("GN 2 sweep endpoints admit no common Sommerfeld table")
                    elif distance >= end_limit:
                        issues.add("GN 2 sweep incompatible with the first-frequency table")
            count = 1
    if not triggers:
        issues.add("no historical execution trigger")
    if requests > 2**31 - 1:
        issues.add("field count exceeds native integer range")
    return (
        issues,
        setup,
        dict(triggers=triggers, frequency_visits=samples, observation_bound=requests),
    )


def _limits(controls, profile, dims):
    issues = set()
    ports, drives = set(), set()
    loads = sources = networks = 0
    for c in controls:
        key, i, f = c.code, c.ints, c.reals
        if key not in CONTROLS:
            issues.add("unreviewed control or external file effect")
            continue
        try:
            if key == "EX":
                sources += 1
                if i[0] != 0:
                    issues.add("source outside the reviewed voltage-drive protocol")
                elif dims:
                    drives.add(dims.locate(i[1], i[2]))
            elif key in ("TL", "NT"):
                networks += 1
                if dims:
                    ports.update((dims.locate(*i[:2]), dims.locate(*i[2:])))
                if key == "TL" and not f[0]:
                    issues.add("zero transmission line impedance")
            elif key == "LD":
                loads += 1
                if i[0] not in range(-1, 6) or min(i[1:]) < 0 or i[3] and i[3] < i[2]:
                    issues.add("invalid LOAD range")
                elif dims and i[0] != -1:
                    dims.locate(i[1], i[2] or 1)
                    dims.locate(i[1], i[3] or i[2] or 1)
            elif key == "GN" and (i[0] not in (-1, 0, 1, 2) or i[1] < 0):
                issues.add("invalid ground selector")
            elif key == "RP" and i[0] not in range(7):
                issues.add("invalid far-field mode")
        except Inapplicable as exc:
            issues.add(str(exc))
    if not sources or sources > 30:
        issues.add("voltage source count outside MAIN storage")
    if loads > (30 if profile == "fixed" else 300):
        issues.add("load count exceeds MAIN storage")
    if networks > 30 or len(ports) > 30:
        issues.add("network count or distinct terminals exceed NETWK storage")
    if profile == "fixed" and len(ports & drives) > 10:
        issues.add("driven network terminals exceed VSRC(10)")
    return issues


def screen(rows, profile):
    """Return profile-level safety findings and required ground-table inputs."""
    if profile not in LIMIT:
        raise ValueError("expected fixed or free")
    try:
        cards = calculation(rows)
    except Inapplicable as exc:
        return Screen((str(exc),), None, {})
    keys = [c.code for c in cards]
    if keys.count("GE") != 1 or keys.count("EN") != 1 or keys[-1] != "EN":
        return Screen(("requires one complete GE to EN job",), None, {})
    split = keys.index("GE")
    structure, ge, controls = cards[:split], cards[split], cards[split + 1 :]
    issues = set()
    if profile == "fixed" and "GH" in keys:
        issues.add("GH absent from January 1981 DATAGN")
    if ge.ints[1] and profile == "free":
        issues.add("external unit 8 geometry file outside the reserve protocol")
    if any(c.code not in GEOMETRY for c in structure):
        issues.add("control before GE")
    dims = None
    sizes = {}
    try:
        dims = dimensions(structure, profile, ge.ints[0])
    except Inapplicable as exc:
        issues.add(str(exc))
    if dims:
        n, m = dims.segments, dims.patches
        limit = LIMIT[profile]
        sizes.update(
            segments=n,
            patches=m,
            equations=n + 2 * m,
            max_junction=dims.max_junction,
            max_basis=dims.max_basis,
        )
        if n + m > limit:
            issues.add(f"expanded structure exceeds DATAGN storage of {limit}")
        if n + 2 * m > 2 * limit or n + 3 * m > 3 * limit:
            issues.add("pivot or current arrays too small")
        # The printed 4,000 complex entries are a block workspace. A
        # larger matrix is safe when at least two columns fit on disk.
        if profile == "fixed" and 2 * (n + 2 * m) > 4000:
            issues.add("insufficient FBLOCK workspace")
    issues.update(_limits(controls, profile, dims))
    frequency_issues, setup, estimate = _frequency(controls)
    issues.update(frequency_issues)
    sizes.update(estimate)
    return Screen(tuple(sorted(issues)), setup if not issues else None, sizes)
