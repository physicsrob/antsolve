"""Check completeness of ordinary observations before comparing the two sides.

Two equal files can both be truncated or have the wrong trigger. Work from
native echoes, section identities and column counts, never the candidate's
interpreter. Incident waves, cylindrical and normalized patterns have their
own more specialized readers.
"""

from collections import defaultdict
from math import cos, floor, log10, sin

from ..reports import ECHO


def _codes(deck):
    active = False
    for line in deck.decode("ascii").splitlines():
        key = line[:2].upper()
        if active:
            yield key
            if key == "EN":
                return
            if key == "NX":
                active = False
        elif key == "GE":
            active = True


def _environment(layout):
    # GF obtains its medium from the file, without a new GN control. Follow
    # the environment printed for the actual solve, including later changes.
    job = 1
    current = None
    result = {}
    for line in layout:
        if not isinstance(line, str):
            continue
        if match := ECHO.fullmatch(line):
            if current == "NX":
                job += 1
            current = match[2]
            serial = int(match[1])
        elif current is not None and line == " " * 34 + "- - - ANTENNA ENVIRONMENT - - -":
            result[job, serial] = None
        elif current is not None and (job, serial) in result:
            if line == " " * 44 + "FREE SPACE":
                result[job, serial] = False
            elif line == " " * 42 + "PERFECT GROUND" or line.startswith(
                " " * 40 + "FINITE GROUND.  "
            ):
                result[job, serial] = True
    return result


def _pattern(grid, rows, grounded):
    nt, nphi, option, values = grid
    start, phi, dt, dp = values[:4]
    # RDPAT averages only a two-dimensional pattern. I4 ending in 2
    # requests the average without the ordinary angular rows.
    if option % 10 == 2 and min(nt, nphi) > 1:
        if rows:
            raise ValueError("unexpected rows for average-only RP")
        return
    if min(nt, nphi) < 1 or nt * nphi > 10_000_000:
        raise ValueError("invalid reference RP dimensions")
    if grounded:
        theta = start - dt
        keep = []
        for _ in range(nt):
            theta += dt
            if theta <= 90.01:
                keep.append(theta)
    else:
        keep = [start + i * dt for i in range(nt)]
    if not keep or len(rows) != len(keep) * nphi:
        raise ValueError("missing or extra RP rows")
    # The echo has six significant figures. Bound the possible error in
    # each echoed coordinate, including the accumulated step. The two actual
    # listings must *still* agree exactly on every printed angle.
    terr = 0.005000001 + 5e-6 * (abs(start) + (nt - 1) * abs(dt))
    perr = 0.005000001 + 5e-6 * (abs(phi) + (nphi - 1) * abs(dp))
    for k, row in enumerate(rows):
        j, i = divmod(k, len(keep))
        if abs(row[0] - keep[i]) > terr or abs(row[1] - (phi + j * dp)) > perr:
            raise ValueError("wrong RP angles or row order")


def _half_digit(value, places=5):
    """Control echoes have E13.5 precision, frequency headers E11.4."""
    return 0.5 * 10.0 ** (floor(log10(abs(value))) - places) if value else 0.0


def _frequencies(tables, count, sweep):
    """Check the visits of a consumed FR, allowing its printed echo to round."""
    ratio, expected, step = sweep
    headers = [t.frequency_mhz for t in tables if t.kind == "frequency"]
    if len(headers) != count:
        raise ValueError("missing or extra frequency headers")
    error, delta = _half_digit(expected), _half_digit(step)
    for actual in headers:
        if abs(actual - expected) > error + _half_digit(actual, 4) + 1e-12 * actual:
            raise ValueError("wrong frequency or sweep order")
        if ratio:
            # Propagate both errors through the product, including their product.
            error = error * abs(step) + (abs(expected) + error) * delta
            expected *= step
        else:
            error += delta
            expected += step


def _near(grid, rows):
    """NFPAT visits X first and prints Cartesian coordinates even for mode 1."""
    (mode, nx, ny, nz), values = grid
    if mode not in (0, 1) or min(nx, ny, nz) < 0 or len(rows) != nx * ny * nz:
        raise ValueError("invalid or incomplete near-field grid")
    rounding = tuple(map(_half_digit, values))
    for index, row in enumerate(rows):
        offsets = index % nx, index // nx % ny, index // (nx * ny)
        points = [values[j] + i * values[j + 3] for j, i in enumerate(offsets)]
        errors = [rounding[j] + i * rounding[j + 3] for j, i in enumerate(offsets)]
        if mode:
            radius, phi, theta = points
            degree = 1.745329252e-2  # NFPAT, both builds
            phi, theta = phi * degree, theta * degree
            rho = radius * sin(theta)
            points = rho * cos(phi), rho * sin(phi), radius * cos(theta)
            # An angular uncertainty in radians moves a point by at most r*d.
            z_error = errors[0] + abs(radius) * degree * errors[2]
            xy_error = z_error + abs(rho) * degree * errors[1]
            errors = xy_error, xy_error, z_error
        if any(abs(row[j] - points[j]) > 0.000050001 + errors[j] for j in range(3)):
            raise ValueError("wrong near-field coordinates or row order")


def _print_rows(segments, ints):
    mode, tag, first, last = ints
    if mode == -1:
        return ()
    if mode == -2 or first == 0:
        return segments
    selected = tuple(s for s in segments if not tag or s[1] == tag)
    return selected[first - 1 : last or first]


def _check_solutions(tables, count, prints, needs_solve, ports, networks):
    kinds = [t.kind for t in tables]
    feeds = kinds.count("feed")
    if (count > 1 or needs_solve) and feeds != count:
        raise ValueError("missing or extra feed solutions")
    for table in tables:
        if table.kind == "feed" and [row[:2] for row in table.rows] != ports:
            raise ValueError("missing or out-of-order EX feeds")
    if kinds.count("power") != feeds:
        raise ValueError("missing or extra power budget")
    if networks:
        declarations = sum(len(t.rows) for t in tables if t.kind in ("NT", "TL"))
        if declarations != networks * feeds or kinds.count("terminal") != feeds:
            raise ValueError("missing or extra network declarations or terminal tables")
    for kind, expected in prints.items():
        if kinds.count(kind) != (feeds if expected else 0):
            raise ValueError(f"missing or extra {kind} tables")
        for t in tables:
            if t.kind == kind and tuple(r[:2] for r in t.rows) != expected:
                raise ValueError(f"missing or out-of-order {kind} rows")
    return feeds


def validate(report, deck=None):
    """Constrain reference data independently of the candidate report."""
    if deck is not None and tuple(_codes(deck)) != tuple(c[2] for c in report.controls):
        raise ValueError("control sequence differs from the deck")
    groups = defaultdict(list)
    for table in report.tables:
        groups[table.job, table.card_number].append(table)
    counts = report.segment_counts()
    if len(counts) != report.controls[-1][0]:
        raise ValueError("missing or extra segment count")
    incident = {t.job for t in report.tables if t.kind in ("incident", "receiving")}
    environment = _environment(report.layout)
    active = None
    for job, serial, code, ints, values in report.controls:
        if job in incident:
            continue  # The plane-wave reader checks each incidence separately.
        if job != active:
            active, count, near, far, grounded = job, 1, None, None, False
            sweep = None
            needs_solve = True
            ports = []
            networks = 0
            group = None
            segments = tuple(
                (r[0], r[-1]) for t in groups[job, 0] if t.kind == "segment" for r in t.rows
            )
            if len(segments) != counts[job - 1] or any(
                number != i for i, (number, _) in enumerate(segments, 1)
            ):
                raise ValueError("incomplete or out-of-order segment table")
            prints = {"current": segments, "charge": ()}
        if code in ("PT", "PQ"):
            prints["current" if code == "PT" else "charge"] = _print_rows(segments, ints)
            continue
        if code == "PL":
            continue
        previous, group = group, code
        if code in ("NT", "TL"):
            group = "network"
            # A new group replaces the preceding network. A first card with
            # I2=-1 cancels it. NETWK prints each active card once per solve.
            if previous != group:
                networks = 0
            if ints[1] != -1:
                networks += 1
        # A nonzero XQ leaves the previous declaration group open. The
        # next EX may then be pending until a later structural change.
        if code == "XQ" and ints[0]:
            group = previous
        if code in ("FR", "GN", "KH", "EK") or (
            group in ("LD", "EX", "network") and previous != group
        ):
            needs_solve = True
        if code == "EX":
            if previous != "EX":
                ports.clear()
            tag, position = ints[1:3]
            selected = [s for s in segments if not tag or s[1] == tag]
            if not 1 <= position <= len(selected):
                raise ValueError("EX outside segmentation table")
            number, actual_tag = selected[position - 1]
            ports.append((actual_tag, number))
        if code == "FR":
            count = ints[1] or 1
            sweep = ints[0], values[0], values[1]
        elif code == "GN":
            grounded = ints[0] != -1
        if code not in ("RP", "XQ", "NE", "NH", "WG"):
            continue
        tables = groups[job, serial]
        if (
            code == "XQ"
            and not ints[0]
            and (previous == "RP" or (count == 1 and previous in ("NE", "NH")))
        ):
            if tables:
                raise ValueError("unexpected output after an observation")
            group = previous
            continue
        medium = environment.get((job, serial))
        if medium is not None:
            grounded = medium
        if code in ("NE", "NH"):
            near = (code, (ints, values))
            if count > 1:
                if tables:
                    raise ValueError("premature observation during a frequency sweep")
                continue  # Deferred. A subsequent NE or NH replaces it.
        if code == "RP":
            far = None if ints[0] == 1 else (ints[1] or 1, ints[2] or 1, ints[3], values)
        elif code == "XQ" and ints[0]:
            far = (91, 2 if ints[0] == 3 else 1, 0, (0, 90 if ints[0] == 2 else 0, 1, 90))
        if sweep is not None:
            _frequencies(tables, count, sweep)
            sweep = None
        if code == "WG":
            # The saved operator consumes the frequency header. A subsequent
            # drive can use it without repeating that header.
            count = 1
            continue
        feeds = _check_solutions(tables, count, prints, needs_solve, ports, networks)
        needs_solve = False
        # A solve-only XQ may leave a previously deferred request pending.
        if code == "XQ" and not ints[0] and feeds and previous not in ("NE", "NH"):
            if any(t.kind in ("NE", "NH", "RP", "average") for t in tables):
                raise ValueError("unexpected fields on a solve-only XQ")
            count = 1
            continue
        required = []
        if near:
            required.append(near)
        if far and (near is None or count > 1):
            required.append(("RP", far))
            if min(far[:2]) > 1 and far[2] % 10:
                required.append(("average", 1))
            far = None
        actual = [t for t in tables if t.kind in ("NE", "NH", "RP", "average")]
        if len(actual) != count * len(required):
            raise ValueError(f"missing or extra observation at {job}/{serial} {code}")
        for i, table in enumerate(actual):
            kind, spec = required[i % len(required)]
            if table.kind != kind:
                raise ValueError("wrong observation order")
            if kind == "RP":
                _pattern(spec, table.rows, grounded)
            elif kind in ("NE", "NH"):
                _near(spec, table.rows)
            elif len(table.rows) != spec:
                raise ValueError(f"missing or extra {kind} rows")
        count, near = 1, None
