"""GFIL, FBNGF and GFOUT report sections for the selected host layout."""


def _box(text=""):
    return f"     **{text:80}**"


def header(saved, layout, verbose):
    model = saved.model
    n, m = model.n, len(model.patches)
    stars = "     " + "*" * 84
    yield "\n" * 4
    yield stars
    yield stars
    yield _box()
    yield _box(" NUMERICAL GREEN'S FUNCTION")
    yield _box(f" NO. SEGMENTS ={n:4d}          NO. PATCHES ={m:4d}")
    if saved.sections > 1:
        yield _box(f" NO. SYMMETRIC SECTIONS ={saved.sections:4d}")
    if saved.native:
        yield _box(
            f" N.G.F. MATRIX -  CORE STORAGE ={saved.storage:7d} COMPLEX NUMBERS,  CASE{saved.case:2d}"
        )
    else:
        yield _box(
            f" {saved.solver.upper()} CHECKPOINT - DENSE LU, {saved.storage} COMPLEX NUMBERS"
        )
    if saved.case >= 3:
        size = model.cell_unknowns * model.unknowns
        yield _box(f"                   MATRIX SIZE ={size:7d} COMPLEX NUMBERS")
    yield _box(f" FREQUENCY ={model.f:12.5E} MHZ.")
    if model.ground == 1:
        yield _box(" PERFECT GROUND")
    elif model.ground != -1:
        eps, sigma = model.soil
        method = (
            "SOMMERFELD SOLUTION" if model.ground == 2 else "REFLECTION COEFFICIENT APPROXIMATION"
        )
        yield _box(f" FINITE GROUND.  {method}")
        yield _box(f" GROUND PARAMETERS - DIELECTRIC CONSTANT ={eps:12.5E}")
        yield _box(f"                     CONDUCTIVITY ={sigma:12.5E} MHOS/M.")
    yield _box()
    width = 78 if layout == "nec1981" else 76
    for comment in saved.comments:
        yield "     ** " + comment[:width].ljust(width) + " **"
    yield _box()
    yield stars
    yield stars
    yield "\n" * 4
    if verbose:
        yield " " * 39 + "NUMERICAL GREEN'S FUNCTION DATA"
        yield " " * 41 + "COORDINATES OF SEGMENT ENDS"
        yield " " * 51 + "(METERS)"
        yield "     SEG.           - - - END ONE - - -                          - - - END TWO - - -"
        yield "      NO.      X              Y              Z              X              Y              Z"
        for i, wire in enumerate(saved.segments, 1):
            yield f" {i:7d}" + "".join(f"{x:15.6E}" for x in (*wire.a, *wire.b))


def extension(saved, added, layout):
    """Project the native block partitions without creating scratch tapes."""
    yield f"\n\n N.G.F. - NUMBER OF NEW UNKNOWNS IS{added:4d}"
    if not added or not saved.native:
        return
    n = saved.model.unknowns
    limit = 4000 if layout == "nec1981" else 5000**2
    available = limit - saved.storage
    work = (2 * n + added) * added
    if work <= available:
        return
    if saved.case >= 3 and work <= limit and n * added <= available:
        mode, rows, cols = 2, n, added
    else:
        space = available if saved.case < 3 else limit
        mode = 4 if added**2 > space else 3
        cols = min(space // (2 * n + added), space // (2 * added))
        if saved.case >= 3:
            cols = min(cols, available // n)
        if cols <= 0:
            raise ValueError("insufficient storage for historical NGF block layout")
        rows = min(n, (space - n * cols) // added)
        if rows <= 0:
            raise ValueError("insufficient storage for historical NGF row layout")
    bx, bl = (n - 1) // rows, (added - 1) // cols
    yield f" FILE STORAGE FOR NEW MATRIX SECTIONS -  ICASX ={mode:2d}"
    yield f" B FILLED BY ROWS -               NO. BLOCKS ={bx+1:3d}   ROWS PER BLOCK ={rows:3d}   ROWS IN LAST BLOCK ={n-bx*rows:3d}"
    yield f" B BY COLUMNS, C AND D BY ROWS -  NO. BLOCKS ={bl+1:3d}    R/C PER BLOCK ={cols:3d}    R/C IN LAST BLOCK ={added-bl*cols:3d}"


def storage(saved):
    yield "\n\n\n ****NUMERICAL GREEN'S FUNCTION FILE ON TAPE 20 ****"
    if not saved.native:
        yield f"     ANTSOLVE {saved.solver.upper()} CHECKPOINT, REQUIRES MATCHING SOLVER AND MESH"
    yield f"     MATRIX STORAGE -{saved.storage:7d} COMPLEX NUMBERS\n\n\n"
