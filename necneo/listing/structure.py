"""Frequency setup, historical storage diagnostics, loads and environment."""

from ..kernels import NEC2
from ..ngf.factors import Storage


def _load_row(load, layout):
    kind, tag, lo, hi, r, x, c = load
    labels = (tag, lo, hi)
    row = "".join(f"{i:{n}d}" if i else " " * n for i, n in zip(labels, (8, 5, 5), strict=True))
    if not any(labels):
        row = "    ALL".ljust(18) if layout == "nec1981" else "     ALL".ljust(18)
    slots = (r, x, c, 0, 0, 0)
    if kind == 4:
        slots = (0, 0, 0, r, x, 0)
    elif kind == 5:
        slots = (0, 0, 0, 0, 0, r)
    if layout == "nec1981":
        labels = (
            " SERIES   ",
            "PARALLEL  ",
            "SERIES (PER METER)  ",
            "PARALLEL (PER METER)",
            "FIXED IMPEDANCE     ",
            "  WIRE    ",
        )
    else:
        labels = (
            " SERIES ",
            "PARALLEL",
            " SERIES (PER METER) ",
            "PARALLEL (PER METER)",
            "FIXED IMPEDANCE ",
            "  WIRE  ",
        )

    def field(v):
        visible = abs(v) >= 1e-20 if layout == "nec1981" else abs(v) > 1e-30
        return f"{v:13.4E}" if visible else " " * 13

    row += "   " + "".join(map(field, slots)) + "   " + labels[kind]
    if len(row) != 102 + len(labels[kind]):
        raise ValueError("load row overflow")
    return row


def blocks(layout, event):
    """Reproduce the 1981 FBLOCK partition in the report. The solve stays in memory."""
    if event.green and not event.writes_green:
        return None
    model = event.model
    if layout != "nec1981" or model.n + len(model.patches) > 300:
        return None
    storage = Storage.for_job(
        model.unknowns,
        model.cell_unknowns,
        "fixed-bz",
        reserve=event.writes_green and event.ordinal == 1,
    )
    return storage if storage.case >= 3 else None


def _screen(screen):
    yield " " * 40 + "RADIAL WIRE GROUND SCREEN"
    yield " " * 40 + f"{screen.count:5d} WIRES"
    yield " " * 40 + f"WIRE LENGTH={screen.length:8.2f} METERS"
    yield " " * 40 + f"WIRE RADIUS={screen.radius:10.3E} METERS"


def terrain(grid):
    yield "\n\n\n" + " " * 31 + "- - - FAR FIELD GROUND PARAMETERS - - -\n\n"
    if grid.report_screen is not None:
        yield from _screen(grid.report_screen)
    if grid.cliff:
        cliff = grid.cliff
        kind = "LINEAR" if grid.mode in (2, 5) else "CIRCLE"
        yield " " * 40 + f"{kind} CLIFF"
        yield " " * 40 + f"EDGE DISTANCE={cliff.distance:9.2f} METERS"
        yield " " * 40 + f"HEIGHT={cliff.height:8.2f} METERS"
        yield " " * 40 + "SECOND MEDIUM -"
        yield " " * 40 + f"RELATIVE DIELECTRIC CONST.={cliff.permittivity:7.3f}"
        yield " " * 40 + f"CONDUCTIVITY={cliff.conductivity:10.3E} MHOS"


def matrix(result, layout, saved):
    model = result.execution.model
    sol = result if result.execution.writes_green else result.solution
    yield "\n\n\n" + " " * 31 + "- - - STRUCTURE IMPEDANCE LOADING - - -\n"
    if not model.loads and saved is not None and saved.loading:
        yield " " * 36 + "LOADING ONLY IN N.G.F. SECTION"
    elif not model.loads:
        yield " " * 35 + "THIS STRUCTURE IS NOT LOADED"
    else:
        yield "\n       LOCATION          RESISTANCE   INDUCTANCE  CAPACITANCE       IMPEDANCE (OHMS)     CONDUCTIVITY    TYPE"
        yield "    ITAG FROM THRU          OHMS        HENRYS       FARADS        REAL      IMAGINARY    MHOS/METER"
        for load in model.loads:
            yield "\n" + _load_row(load, layout)
        if sol.multiply_loaded:
            yield "\n          NOTE, SOME OF THE ABOVE SEGMENTS HAVE BEEN LOADED TWICE - IMPEDANCES ADDED"
    yield "\n\n\n" + " " * 34 + "- - - ANTENNA ENVIRONMENT - - -\n"
    if model.ground == -1:
        yield " " * 44 + "FREE SPACE"
    elif model.ground == 1:
        yield " " * 42 + "PERFECT GROUND"
    else:
        if model.screen:
            yield from _screen(model.screen)
            yield " " * 40 + "MEDIUM UNDER SCREEN -"
        eps, sigma = model.soil
        imag = -NEC2.soil_loss * sigma * float(sol.geometry.wavelength)
        method = (
            "SOMMERFELD SOLUTION" if model.ground == 2 else "REFLECTION COEFFICIENT APPROXIMATION"
        )
        yield " " * 40 + "FINITE GROUND.  " + method
        yield " " * 40 + f"RELATIVE DIELECTRIC CONST.={eps:7.3f}"
        yield " " * 40 + f"CONDUCTIVITY={sigma:10.3E} MHOS/METER"
        yield " " * 40 + f"COMPLEX DIELECTRIC CONSTANT={eps:12.5E}{imag:12.5E}"
    # NEC2DX MAIN jumps from 324 to 333 when the saved system has no
    # extension. The 1981 layout still reports the fill and factor timers.
    if saved is not None and saved.native and result.added_unknowns == 0 and layout == "nec2d":
        return
    if (storage := blocks(layout, result.execution)) and storage.transposed:
        yield f" CP TIME TAKEN FOR FACTORIZATION = {sol.factor_seconds:12.5E}"
    yield "\n\n\n" + " " * 32 + "- - - MATRIX TIMING - - -\n"
    yield " " * 24 + f"FILL={sol.fill_seconds:9.3f} SEC.,  FACTOR={sol.factor_seconds:9.3f} SEC."
