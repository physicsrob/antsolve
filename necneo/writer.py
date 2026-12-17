"""Emit the ordered NEC-2 report from the completed action stream."""

from itertools import groupby
from time import process_time

from .cards import CONTROL, GEOMETRY
from .listing import fields, solution, structure
from .listing.geometry import geometry_records
from .ngf import listing as ngf

LAYOUTS = ("nec2d", "nec1981")


def _echo(number, card):
    row = f" ***** DATA CARD NO.{number:3d}   {card.code} {card.ints[0]:3d}"
    row += "".join(f" {i:5d}" for i in card.ints[1:])
    row += "".join(f" {x:12.5E}" for x in card.reals)
    if len(row) != 128:
        raise ValueError(f"control echo overflow at line {card.line}")
    return row


def _sections(result, layout, saved):
    event = result.execution
    sol = result if event.writes_green else result.solution
    if event.ordinal == 1 and (blocks := structure.blocks(layout, event)):
        count, width, last = blocks.blocks, blocks.width, blocks.last
        yield f"\n\n MATRIX FILE STORAGE -  NO. BLOCKS={count:5d} COLUMNS PER BLOCK={width:5d} COLUMNS IN LAST BLOCK={last:5d}"
        if blocks.case == 4:
            yield " SUBMATRICIES FIT IN CORE"
        elif blocks.case == 5:
            count, width, last = blocks.mode_blocks, blocks.mode_width, blocks.mode_last
            yield f" SUBMATRIX PARTITIONING -  NO. BLOCKS={count:5d} COLUMNS PER BLOCK={width:5d} COLUMNS IN LAST BLOCK={last:5d}"
    if event.frequency_header:
        yield "\n\n\n\n" + " " * 33 + "- - - - - - FREQUENCY - - - - - -\n"
        yield " " * 36 + f"FREQUENCY={event.model.f:11.4E} MHZ"
        yield " " * 36 + f"WAVELENGTH={float(sol.geometry.wavelength):11.4E} METERS"
        yield "\n\n\n\n" + " " * 20 + f"APPROXIMATE INTEGRATION EMPLOYED FOR SEGMENTS MORE THAN{event.kh:8.3f} WAVELENGTHS APART"
        if event.model.ek:
            yield "\n" + " " * 20 + "THE EXTENDED THIN WIRE KERNEL WILL BE USED"
    if event.matrix_setup:
        yield from structure.matrix(result, layout, saved)
    if event.writes_green:
        yield from ngf.storage(result.file)
        return
    if event.receiving_segment:
        if result.receiving:
            yield from solution.receiving(result.receiving)
        return
    if event.new_solution:
        yield from solution.records(result)
        yield from solution.coupling_records(result.coupling)
    for obs in result.observations:
        if obs.grid.kind == "RP" and obs.grid.mode == 1:
            yield from fields.ground_wave(obs)
        elif obs.grid.kind == "RP":
            if obs.grid.mode >= 2:
                yield from structure.terrain(obs.grid, result.execution.model.screen)
            yield from fields.pattern(obs, float(sol.geometry.wavelength))
        else:
            yield from fields.near(obs)
    if result.impedance_sweep:
        yield from solution.impedance(result.impedance_sweep)


def records(program, results, layout, elapsed=0.0):
    """Preserve card echoes, including controls that do not produce a solution."""
    if layout not in LAYOUTS:
        raise ValueError("Unknown listing layout")
    # Part II MA72 and MA789 read 13 A6 words after the two-column label.
    # The later ports use 19 A4 words. Preserve trailing columns and spaces.
    comment_width = 78 if layout == "nec1981" else 76
    started = process_time()
    results = tuple(results)
    groups = groupby(results, lambda result: result.execution.trigger.line)
    line, group = next(groups, (None, None))
    first = True
    jobs = {r.execution.job: r for r in reversed(results)}
    files = {r.execution.trigger.line:r.file for r in results if r.execution.writes_green}
    job = 0
    for c in program.cards:
        if first:
            job += 1
            geometry = []
            model = program.structures[job - 1]
            initial = jobs.get(job)
            saved = None
            border = " " * 33 + "*" * (45 if layout == "nec2d" else 36)
            yield "1\n\n\n\n" + border
            banner = (
                "NEC-Neo, 1981 storage layout emulated"
                if initial and structure.blocks(layout, initial.execution)
                else "NEC-Neo"
            )
            yield "\n" + " " * 36 + f"NUMERICAL ELECTROMAGNETICS CODE ({banner})"
            yield "\n" + border
            yield "\n\n\n\n" + " " * 37 + "- - - - COMMENTS - - - -\n\n"
            first, count = False, 0
        if c.code in ("CM", "CE"):
            yield " " * 25 + c.raw[2 : 2 + comment_width].ljust(comment_width)
        if c.code in GEOMETRY and c.code != "GE":
            geometry.append(c)
        if c.code == "GF":
            source = initial.execution.green
            saved = source.external or files[source.line]
            yield from ngf.header(saved, layout, c.ints[0])
        if c.code == "GE":
            yield from geometry_records(
                model, geometry, c.ints[0], layout,
                saved_count=saved.model.n if saved else 0,
                saved_patches=len(saved.model.patches) if saved else 0,
                extension=ngf.extension(saved, initial.added_unknowns, layout) if saved else (),
            )
        if c.code in CONTROL:
            count += 1
            yield _echo(count, c)
        if c.line in program.near_replacements:
            yield "\n\n\n          WHEN MULTIPLE FREQUENCIES ARE REQUESTED, ONLY ONE NEAR FIELD CARD CAN BE USED -"
            yield "          LAST CARD READ IS USED"
        if c.line == line:
            for result in group:
                yield from _sections(result, layout, saved)
            line, group = next(groups, (None, None))
        if c.line in program.completed_triggers:
            yield "\n" * 5
        if c.code == "NX":
            first = True
    if line is not None:
        raise AssertionError("unconsumed execution")
    elapsed += process_time() - started
    yield f"\n RUN TIME ={elapsed:10.3f}"
