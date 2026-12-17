"""Associate RP 2–6 tables with their far-field ground declarations."""

import re

from . import reports

_START = "- - - FAR FIELD GROUND PARAMETERS - - -"
_END = "- - - RADIATION PATTERNS - - -"
_SCREEN = re.compile(
    r"RADIAL WIRE GROUND SCREEN\n(0|[1-9]\d*) WIRES\n"
    r"WIRE LENGTH= *\d+\.\d{2} METERS\nWIRE RADIUS= *\d\.\d{3}E[+-]\d{2} METERS\n"
)
_CLIFF = re.compile(
    r"(LINEAR|CIRCLE) CLIFF\nEDGE DISTANCE= *-?\d+\.\d{2} METERS\n"
    r"HEIGHT= *-?\d+\.\d{2} METERS\nSECOND MEDIUM -\n"
    r"RELATIVE DIELECTRIC CONST\.= *\d+\.\d{3}\n"
    r"CONDUCTIVITY= *-?\d\.\d{3}E[+-]\d{2} MHOS\n"
)


def _mode(block, free_space):
    screen = _SCREEN.match(block)
    if screen:
        # In free space RDPAT writes exactly zero wires for RP 4. The
        # saved dimensions may still describe a previously cancelled GN.
        if (screen[1] == "0") != free_space:
            return None
        block = block[screen.end() :]
        if not block:
            return 4
    if free_space:
        return None
    cliff = _CLIFF.fullmatch(block)
    if cliff:
        return (2 if cliff[1] == "LINEAR" else 3) + (3 if screen else 0)
    return None


def verified(report: reports.Report):
    """Require a parsed table and the correct preceding header at every frequency.

    The ordinary layout check compares the entire header, including values.
    The screen printed under ANTENNA ENVIRONMENT is a separate declaration.
    """
    tables = iter(t for t in report.tables if t.kind == "RP")
    modes = {}
    block = None
    free_space = False
    for line in report.layout:
        if not isinstance(line, str) or not line.strip():
            continue
        line = line.strip()
        if line == "- - - ANTENNA ENVIRONMENT - - -":
            free_space = False
        elif line == "FREE SPACE":
            free_space = True
        elif line == _START:
            block = []
        elif line == _END:
            table = next(tables, None)
            if table is None:
                return set()
            key = (table.job, table.card_number)
            mode = _mode("".join(block), free_space) if block else None
            modes[key] = mode if modes.get(key, mode) == mode else None
            block = None
        elif block is not None:
            block.append(line + "\n")
    if next(tables, None) is not None:
        return set()
    return {(*key, mode) for key, mode in modes.items() if mode}
