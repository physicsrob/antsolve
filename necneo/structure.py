"""Expand geometry in card order and resolve topology once at GE."""

import math
from dataclasses import replace

from .cards import GEOMETRY, Card, DeckError, _require
from .model import Model, Wire
from .surfaces import build_surfaces
from .topology import connect_wires
from .transforms import transform_wires
from .wire_shapes import expand_wire


class GeometryBuilder:
    """A single job's pending geometry. Only added elements can move after GF."""

    def __init__(self, dialect: str):
        self.dialect = dialect
        self.geometry: list[Card] = []
        self.wires: list[Wire] = []
        self.pending_gw: Card | None = None
        self.saved: Model | None = None
        self.saved_wires = 0
        self.wire_symmetry = self.cell_segments = 0
        self.has_surfaces = False

    def add(self, c: Card, available: Model | None) -> Model | None:
        """Return the connected structure only on its terminating GE card."""
        key, i, f = c.code, c.ints, c.reals
        if self.pending_gw is not None and key != "GC":
            raise DeckError(c, "zero-radius GW must be followed immediately by GC")
        _require(c, key in GEOMETRY, "expected geometry and GE", DeckError)
        if key == "GF":
            _require(c, not self.geometry, "GF must be the first geometry card", DeckError)
            _require(c, i[0] in (0, 1) and not any(i[1:] + f), "unsupported GF fields")
            _require(c, available, "GF needs a preceding WG or a supplied file", DeckError)
            self.saved = saved = available
            self.wires.extend(saved.wires)
            self.has_surfaces = bool(saved.patches)
            self.saved_wires = len(saved.wires)
            self.geometry.append(c)
            return
        if key != "GE":
            self.geometry.append(c)
        if key in ("GX", "GM", "GR"):
            _require(c, self.wires or self.has_surfaces, "empty geometry", DeckError)
            if len(self.wires) > self.saved_wires:
                self.wire_symmetry, self.cell_segments = transform_wires(
                    c,
                    self.wires,
                    self.saved_wires,
                    self.dialect,
                    self.wire_symmetry,
                    self.cell_segments,
                )
            return
        if key in ("SP", "SM", "SC"):
            self.has_surfaces = True
            self.wire_symmetry = self.cell_segments = 0
            return
        if key in ("GW", "GA", "GH", "GC"):
            self.wire_symmetry = self.cell_segments = 0
            if key == "GW" and not f[6]:
                self.pending_gw = c
                return
            remaining = 4096 - sum(w.n for w in self.wires)
            if key == "GC":
                _require(c, self.pending_gw, "GC without a zero-radius GW", DeckError)
                self.wires.extend(expand_wire(self.pending_gw, remaining, c))
                self.pending_gw = None
            else:
                self.wires.extend(expand_wire(c, remaining))
            return
        if key == "GS":
            _require(c, len(self.geometry) > 1, "empty geometry", DeckError)
            # DATAGN reads only XW1. Neither integer selects a tag range.
            _require(c, f[0] > 0, "nonpositive scale", DeckError)

            def scale(point):
                result = tuple(x * f[0] for x in point)
                _require(c, all(map(math.isfinite, result)), "scale overflow", DeckError)
                return result

            self.wires[self.saved_wires :] = [
                replace(w, a=scale(w.a), b=scale(w.b), radius=scale((w.radius,))[0])
                for w in self.wires[self.saved_wires :]
            ]
            return
        _require(c, i[0] in (-1, 0, 1) and i[1] in (0, 1, 2) and not any(f), "unsupported GE")
        ge = i[0]
        _require(
            c,
            sum(w.n for w in self.wires) <= 4096,
            "segment count exceeds implementation limits",
        )
        _require(c, self.geometry, "empty geometry", DeckError)
        self.wires = connect_wires(c, self.wires, ge)
        if ge and self.wire_symmetry == 2:
            self.cell_segments *= 2
            if self.cell_segments == sum(w.n for w in self.wires):
                self.wire_symmetry = self.cell_segments = 0
        if self.saved_wires or (ge and abs(self.wire_symmetry) > 2):
            self.wire_symmetry = self.cell_segments = 0
        surface = build_surfaces(
            self.geometry,
            self.wires,
            wire_symmetry=self.wire_symmetry,
            saved=self.saved,
        )
        if self.saved:
            self.wire_symmetry = self.cell_segments = 0
        _require(c, not (ge and surface.symmetry), "grounded patch symmetry")
        _require(c, self.wires or surface.patches, "empty geometry", DeckError)
        return Model(
            wires=tuple(self.wires),
            sources=(),
            f=self.saved.f if self.saved else 299.8,
            ground=self.saved.ground if self.saved else -1,
            soil=self.saved.soil if self.saved else (13.0, 0.005),
            screen=self.saved.screen if self.saved else None,
            patches=surface.patches,
            patch_connections=surface.connections,
            symmetry=self.wire_symmetry or surface.symmetry,
            cell_patches=surface.cell_patches,
            cell_segments=self.cell_segments,
            ge=ge,
            suppressed_patches=surface.suppressed,
        )
