"""NEC2DX PL and GE geometry output. The files are returned in memory.

Unit 8 starts unconnected, so a geometry write before PL uses fort.8.
A PL card opens PLTDAT.NEC. Later writes append to that file across NX.
The input program, not the chosen listing layout, determines these effects.
"""

from itertools import groupby
import math

from .geometry import segment_rows
from .pattern import field_columns, phase_deg


def _decimal(value, *, part=False):
    """Match the pinned GNU list-directed double and complex edits."""
    value = float(value)
    if not math.isfinite(value):
        raise ArithmeticError("nonfinite plot value")
    if 0 < abs(value) < 0.1 or abs(value) >= 1e17:
        mantissa, exponent = f"{value:.{17 if part else 16}E}".split("E")
        number = f"{mantissa}E{int(exponent):+04d}"
        return number if part else number.rjust(26)
    number = f"{value:#.17g}"
    return number if part else number.rjust(21) + " " * 5


def _complex(z):
    x, y = _decimal(z.real, part=True), _decimal(z.imag, part=True)
    return f"({x},{y})".rjust(54)


def _geometry(model):
    for row in segment_rows(model):
        real = "".join(map(_decimal, row[:7]))
        yield real + "".join(f"{i:12d}" for i in row[7:10])


def _currents(result, polar, component):
    # MAIN plots only ordinary printed current rows. PT selection on
    # the wires does not suppress the Cartesian patch density records.
    currents = result.solution.currents
    if polar:
        for i in result.execution.currents:
            value = currents[i - 1]
            if polar == 1:
                yield _complex(value)
            else:
                yield _decimal(abs(value)) + _decimal(phase_deg(value))
    if component:
        for vector in result.solution.patch_currents:
            values = vector if component == 4 else vector[component - 1 : component]
            yield "".join(map(_complex, values))


def _near(obs, polar, component, axis):
    if component == 5:
        return  # NFPAT has no write for the peak option in this port.
    for point, vector in zip(obs.points, obs.values, strict=True):
        row = _decimal(point[(axis or 1) - 1])
        values = vector if component == 4 else vector[component - 1 : component]
        for v in values:
            row += _complex(v) if polar == 1 else _decimal(abs(v)) + _decimal(phase_deg(v))
        yield row


def _far(obs, wavelength, axis, field, gain):
    if axis not in (1, 2):
        return
    if field in (1, 2):
        mag, phase, _ = field_columns(obs.values, wavelength, obs.grid.distance)
    gains = obs.pattern.first_db, obs.pattern.second_db, obs.pattern.total_db
    for row, point in enumerate(obs.points):
        angle = _decimal(point[axis - 1])
        if field in (1, 2):
            yield angle + _decimal(mag[row, field - 1]) + _decimal(phase[row, field - 1])
        if gain in (1, 2, 3):
            yield angle + _decimal(gains[gain - 1][row])


def _rows(result, flags):
    mode, i, j, k = flags
    if mode == 1 and result.execution.new_solution:
        yield from _currents(result, i, j)
    for obs in result.observations:
        if mode == 2 and obs.grid.kind in ("NE", "NH"):
            yield from _near(obs, i, j, k)
        if mode == 3 and obs.grid.kind == "RP" and obs.grid.mode != 1:
            yield from _far(obs, float(result.solution.geometry.wavelength), i, j, k)


def plot_artifacts(program, results) -> dict[str, bytes]:
    """Project already computed results with the PL selectors active at each trigger."""
    if program.dialect != "free" or not any(
        c.code == "PL" or (c.code == "GE" and c.ints[1]) for c in program.cards
    ):
        return {}
    models = {e.job: e.model for e in reversed(program.executions)}
    groups = groupby(results, lambda r: r.execution.trigger.line)
    line, group = next(groups, (None, ()))
    files = {}
    name = "fort.8"
    flags = (0, 0, 0, 0)
    job = 0
    for card in program.cards:
        if card.code == "GE":
            job += 1
            # DATAGN writes geometry before MAIN clears the old flags.
            if (card.ints[1] or flags[0] == 1) and models[job].n:
                files.setdefault(name, []).extend(_geometry(models[job]))
            flags = (0, 0, 0, 0)
        elif card.code == "PL":
            flags = card.ints
            name = "PLTDAT.NEC"
            files.setdefault(name, [])
        if card.line == line:
            for result in group:
                if flags[0]:
                    files[name].extend(_rows(result, flags))
            line, group = next(groups, (None, ()))
    if line is not None:
        raise ValueError("plot results do not match the input program")
    return {
        path: "".join(row + "\n" for row in rows).encode("ascii") for path, rows in files.items()
    }
