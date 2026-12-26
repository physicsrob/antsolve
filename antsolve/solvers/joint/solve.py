"""Dense reciprocal surface solve at one frequency, optionally over a half-space."""

from copy import copy
from dataclasses import dataclass, field, replace
from numbers import Integral

import torch

from . import budget, fields, mesh, metal, modes as angular, ports, power, round as circular
from . import _envelope, _jacket, composite
from ._earth import Earth
from .assembly import Reactions, live
from .bond import BondedRod
from .types import K_PER_HZ, Currents, _shape, _tensor


def _materials(value, solids):
    sizes = [composite.material_count(s) for s in solids]
    count = sum(sizes)
    if not count and value is None:
        return ()
    if value is None or not count:
        raise ValueError("supply solid and epsilon_r together")
    shape = _shape(value, "epsilon_r")
    if shape != (count,) and not (count == 1 and shape == ()):
        raise ValueError(f"epsilon_r requires {count} finite values in solid order")
    x = _tensor(value, "epsilon_r")
    if count == 1 and x.ndim == 0:
        x = x.reshape(1)
    if not torch.isfinite(x).all():
        raise ValueError(f"epsilon_r requires {count} finite values in solid order")
    if (x.real <= 0).any() or (x.imag > 0).any():
        raise ValueError("epsilon_r requires positive real part and nonpositive imaginary part")
    if count == len(solids):
        return x.unbind()
    return tuple(row[0] if n == 1 else row for row, n in zip(x.split(sizes), sizes, strict=True))


def _translations(shifts, count):
    if shifts is None:
        return tuple(torch.zeros(3, dtype=torch.float64, device="cpu") for _ in range(count))
    if _shape(shifts, "shifts") != (count, 3):
        raise ValueError(f"shifts must contain {count} finite Cartesian translations in metres")
    # Keep each row independent when only one placement is a live variable.
    if isinstance(shifts, (tuple, list)):
        rows = tuple(_tensor(t, "shifts", real=True) for t in shifts)
    else:
        rows = _tensor(shifts, "shifts", real=True).unbind()
    if any(not torch.isfinite(v).all() for v in rows):
        raise ValueError(f"shifts must contain {count} finite Cartesian translations in metres")
    return rows


def _order(value, low, high, name):
    if not isinstance(value, Integral) or isinstance(value, bool) or not low <= value <= high:
        raise ValueError(f"{name} must be an integer between {low} and {high}")
    return int(value)


def _conductivities(metals, value, k):
    if value is None:
        return (None,) * len(metals)
    from . import loss

    values = value if isinstance(value, (tuple, list)) else (value,)
    if len(values) != len(metals):
        raise ValueError("give a conductivity in S/m or None for each conductor")
    result = []
    for body, x in zip(metals, values, strict=True):
        if x is not None:
            loss.impedances(body, k, x)
            x = float(x)
        result.append(x)
    return tuple(result)


def _snapshot(s):
    return circular.snapshot(s) if isinstance(s, circular.RoundTube) else mesh.snapshot(s)


def _drive(port):
    return (
        circular.drive(port) if isinstance(port.surface, circular.RoundTube) else metal.drive(port)
    )


def _prepare_drives(regions, owners, metals, conductivity):
    # Remember the support of every port before projecting to the current
    # basis. Tested weights can mask small or cancelling impressed fields.
    # Snapshot the gradient once so both checks see exactly the same values.
    regions = tuple(
        replace(p, drive=mesh.coordinates(p.drive, name="drive").copy())
        if isinstance(p.surface, circular.RoundTube)
        else p
        for p in regions
    )
    drives = ports.drives(regions, owners, metals, test=_drive)
    free = [
        [True] * body.panels if sigma is None and isinstance(body, circular.RoundTube) else []
        for body, sigma in zip(metals, conductivity, strict=True)
    ]
    for region, owner in zip(regions, owners, strict=True):
        if free[owner]:
            for panel in region.drive.nonzero()[0]:
                free[owner][panel] = False
    return drives, tuple(map(tuple, free))


@dataclass(frozen=True, eq=False)
class PowerSplit:
    """Outgoing watts in air and through the ground interface.

    In free space radiated covers the full sphere. Above an interface
    it covers the sky. Ground terms refer to the incident spectrum in
    air, including modes with no far-field radiation in air.
    """

    radiated: torch.Tensor
    ground_propagating: torch.Tensor
    ground_evanescent: torch.Tensor

    @property
    def ground(self):
        return self.ground_propagating + self.ground_evanescent

    @property
    def total(self):
        """Power leaving the sources, excluding heat in the modeled objects."""
        return self.radiated + self.ground


@dataclass(frozen=True)
class _JacketState:
    radii: tuple
    sources: tuple
    heat: torch.Tensor

    def column(self, i):
        return _JacketState(self.radii, tuple(x[:, i] for x in self.sources), self.heat[:, i])


@dataclass(frozen=True, eq=False)
class SurfaceSolution:
    """One peak-phasor solution, referred to the global coordinate origin.

    Voltage and current are scalars for one feed and vectors in terminal
    order for multiple feeds. Conductor and jacket losses are separate
    vectors in watts per metal body, including zero for uncoated metal.
    """

    k: float
    currents: tuple[Currents, ...]
    voltage: torch.Tensor
    current: torch.Tensor
    relative_residual: float
    conductor_losses: torch.Tensor
    jacket_losses: torch.Tensor
    _incident: tuple[torch.Tensor, ...]
    _plane_wave: tuple[torch.Tensor, torch.Tensor] | None
    _earth: Earth | None = None
    _projected: tuple | None = field(default=None, repr=False)
    _pec_panels: tuple[tuple[bool, ...], ...] | None = field(default=None, init=False, repr=False)

    @property
    def _sources(self):
        """Currents that radiate, including the projected jacket moments."""
        if self._projected is None:
            return self.currents
        return tuple(
            replace(c, j=self._projected[i]) if c.jacket_radius is not None else c
            for i, c in enumerate(self.currents)
        )

    @property
    def impedance(self):
        """Feed impedance in ohms for a single voltage drive."""
        if self.voltage.ndim:
            raise ValueError("use the prepared system's admittance_matrix for multiple ports")
        if self.voltage == 0:
            raise ValueError("a receiving solution has no driven input impedance")
        if self.current == 0:
            raise ArithmeticError("the solved port current is zero")
        return self.voltage / self.current

    @property
    def accepted_power(self):
        """Total real work in watts. Receiving ports are shorted."""
        return ports.accepted(self.voltage, self.current)

    def far_field(self, directions):
        """Complex Cartesian r exp(+jkr) E in volts from the outgoing currents."""
        if self._earth is not None:
            from ._sky import far

            return far(self._sources, self.k, self._earth.eps, directions)
        return fields.far(self._sources, self.k, directions)

    def near_field(self, points):
        """Exterior E and H at points in metres.

        The field of insulation is approximated by its leading current
        moments on the wire. Avoid sampling close to a jacket.
        """
        if self._earth is not None:
            return self._earth.near(self._sources, self.k, points)
        return fields.near(self._sources, self.k, points)

    def pec_residual(self, panels, *, body=0, rings=2, angles=None):
        """Estimate surface RMS tangential electric field in V/m on a straight PEC span.

        Give a zero-based panel index or consecutive indices in path order.
        The panels and both immediate neighbors must be straight, undriven
        parts of a bare round perfect conductor in a free-space transmitting solve.
        Use fixed inputs or torch.no_grad(). The calculation samples twice
        the requested rings and angles, then compares with each coarser rule.
        The default angular count is max(6, 2*m + 2) before doubling.

        The result models both axial and hoop variation near panel seams.
        Compare the same physical span across mesh refinements. Neither the
        residual nor its sampling changes bound the error in any observable.
        """
        from ._resolution import pec_residual

        return pec_residual(self, panels, body=body, rings=rings, angles=angles)

    def radiated_power(self, *, order=None):
        """Outgoing watts in air, over the sky only when ground is present."""
        if self._earth is not None:
            from ._sky import radiated

            return radiated(self._sources, self.k, self._earth.eps, 16 if order is None else order)
        return power.radiated(self._sources, self.k, order=order)

    def power_split(self, *, order=None):
        """Integrate radiation and both transmitted components independently of port work.

        In reception this measures only the scattered field. The shorted
        ports accept zero power even when the scattered power is positive.
        """
        if self._earth is None:
            radiation = self.radiated_power(order=order)
            zero = radiation * 0
            return PowerSplit(radiation, zero, zero)
        from ._sky import powers

        return PowerSplit(
            *powers(self._sources, self.k, self._earth.eps, 16 if order is None else order)
        )

    def absorbed_powers(self, *, order=None):
        """Signed heat in watts for each solid, in preparation order."""
        return power.absorbed_powers(self._sources, self.k, order=order, incident=self._incident)

    def absorbed_power(self, *, order=None):
        """Heat in the detached dielectric solids in watts, excluding wire jackets."""
        return power.absorbed(self._sources, self.k, order=order, incident=self._incident)

    def dissipated_power(self, *, order=None):
        """Total heat in metal, jackets and dielectric solids in watts, excluding soil."""
        return (
            self.conductor_losses.sum()
            + self.jacket_losses.sum()
            + self.absorbed_power(order=order)
        )

    def inward_flux(self, center, half, *, order=8):
        """Net inward real power in watts across an axis-aligned cube in air."""
        return power.flux(
            self._sources,
            self.k,
            center,
            half,
            order=order,
            plane_wave=self._plane_wave,
            earth=self._earth,
        )


class ImageSolution(SurfaceSolution):
    """Currents already include the PEC image. Count outgoing power above z=0."""

    def far_field(self, directions):
        from ._sky import _upper

        n = fields._vector(directions, "directions", batch=True, unit=True)
        _upper(n)
        return fields.far(self.currents, self.k, n)

    def radiated_power(self, *, order=None):
        return power.radiated(self.currents, self.k, order=order, upper=True)

    def power_split(self, *, order=None):
        sky = self.radiated_power(order=order)
        return PowerSplit(sky, sky * 0, sky * 0)


class SurfaceSystem:
    """Reuse a fixed mesh for repeated drives, materials or placements."""

    def __init__(
        self,
        port,
        *,
        frequency_hz,
        sheets=(),
        solid=None,
        solids=(),
        conductivity=None,
        ground=None,
        ground_order=10,
        order=12,
        mutual_order=6,
        modes=None,
        limit_bytes=budget.DEFAULT_LIMIT_BYTES,
        max_matrix_bytes=None,
    ):
        f = mesh.coordinates(frequency_hz, name="frequency_hz")
        if f.ndim != 0 or f <= 0 or f.item() * K_PER_HZ == 0:
            raise ValueError("frequency_hz must be a fixed positive scalar")
        self._k = f.item() * K_PER_HZ
        n = _order(ground_order, 6, 24, "ground_order")
        self._earth = None if ground is None else Earth.make(ground, f.item(), n)
        regions, driven, owners = ports.layout(port)
        self._ports = len(regions)
        self._driven_count = len(driven)
        self._metal = tuple(_snapshot(s) for s in (*driven, *sheets))
        swept = any(isinstance(s, circular.RoundTube) for s in self._metal)
        self._order = _order(order, 4, 20 if swept else 64, "order")
        self._mutual_order = _order(mutual_order, 5, 16, "mutual_order")
        self._conductivity = _conductivities(self._metal, conductivity, self._k)
        solids = tuple(solids)
        if solid is not None:
            if solids:
                raise ValueError("give either solid or solids")
            solids = (solid,)
        self._solids = tuple(composite.snapshot(s) for s in solids)
        self._limit = limit_bytes
        self._matrix_limit = max_matrix_bytes
        self._solution_type = SurfaceSolution
        self._physical = None
        self._guard(False)
        if any(isinstance(r, BondedRod) and r.grounded for r in regions):
            from ._image import ImagePlane, excitation

            if self._earth or self._solids or len(self._metal) != 1 or modes is not None:
                raise ValueError("use only the bonded box ports for a grounded image calculation")
            self._earth = ImagePlane(None, n)
            self._solution_type = ImageSolution
            self._drives, self._physical = excitation(regions, self._metal[0])
            self._pec_panels = ((),)
        else:
            self._drives, self._pec_panels = _prepare_drives(
                regions, owners, self._metal, self._conductivity
            )
        # Either retained coefficient indices (1D) or a dense angular map (2D).
        self._lift = None
        if modes is not None:
            if isinstance(self._metal[0], circular.RoundTube):
                # One highest angular order per path section of the first tube.
                self._lift = circular.restriction(self._metal[0], modes)
            elif not isinstance(modes, tuple) or len(modes) != 2:
                raise ValueError("modes must be (sides around the tube, highest angular order)")
            else:
                lift = angular.projection(self._metal[0], *modes)
                if lift is not None and lift.shape[1] < lift.shape[0]:
                    self._lift = lift.to(torch.complex128)
        self._reactions = Reactions(self._k, self._order, self._mutual_order)
        self._jacket_grams = {}

    @property
    def _bodies(self):
        return self._metal + self._solids

    @property
    def _pec_image(self):
        return self._earth is not None and self._earth.eps is None and self._physical is None

    def _guard(self, gradients, *, columns=1, jacket_bytes=0):
        return budget.guard(
            self.unknowns,
            bodies=len(self._bodies),
            ports=self._ports,
            columns=columns,
            circular=sum(s.n for s in self._metal if isinstance(s, circular.RoundTube)),
            resistive=sum(
                s.n**2
                for s, sigma in zip(self._metal, self._conductivity, strict=True)
                if sigma is not None
            ),
            limit_bytes=self._limit,
            max_matrix_bytes=self._matrix_limit,
            order=max(self._order, self._mutual_order),
            # Explicit image edges are already included in unknowns.
            ground=self._earth is not None and self._physical is None,
            gradients=gradients,
            jacket_bytes=jacket_bytes,
        )

    @property
    def unknowns(self):
        """Number of current coefficients before projection or elimination of internal faces."""
        return sum(s.n for s in self._metal) + 2 * sum(
            composite.edge_count(s) for s in self._solids
        )

    def without_solid(self, index=None):
        """Remove all solids or a single zero-based solid, keeping metal and feeds.

        The returned system shares the unchanged operators. Omit the
        corresponding translation and all permittivities of each
        removed body when solving it.
        """
        other = copy(self)
        if index is None:
            other._solids = ()
        else:
            i = _order(index, 0, len(self._solids) - 1, "solid index")
            other._solids = self._solids[:i] + self._solids[i + 1 :]
        return other

    def without_passive_metals(self):
        """Remove all unconnected passive metals, reusing the driven antenna.

        Port order and dielectric bodies are unchanged. For the new solve,
        omit the passive metal rows from shifts.
        """
        other = copy(self)
        n = self._driven_count
        other._metal = self._metal[:n]
        other._drives = self._drives[:n]
        other._conductivity = self._conductivity[:n]
        other._pec_panels = self._pec_panels[:n]
        return other

    def _configuration(self, shifts, epsilon_r, jacket, *inputs, columns=1):
        shifts = _translations(shifts, len(self._bodies))
        epsilon = _materials(epsilon_r, self._solids)
        layers = _jacket.layers(self._metal, self._k, jacket)
        if self._lift is not None and self._lift.ndim == 1 and any(layers):
            raise ValueError("a jacket requires the full angular order on every section")
        self._guard(
            live((shifts, epsilon, inputs)) or _jacket.differentiable(layers),
            columns=columns,
            jacket_bytes=_jacket.workspace(
                self._metal,
                layers,
                shifts,
                self._order,
                self._matrix_limit,
                columns=max(self._ports, columns),
                pec=self._pec_image,
            ),
        )
        if any(layers):
            radii = tuple(None if j is None else j.outer_radius for j in layers)
            _envelope.check(
                self._metal, self._solids, shifts, radii, ground=self._earth is not None
            )
        return shifts, epsilon, layers

    def _operators(self, shifts, epsilon):
        if self._earth is not None:
            self._earth.validate(self._bodies, self._k, shifts)
        direct = self._reactions.assemble(
            self._metal, self._solids, self._conductivity, shifts, epsilon
        )
        if self._earth is not None:
            direct = self._earth.apply(direct, self._bodies, self._k, shifts)
        return direct

    def _solve(self, config, rhs):
        shifts, epsilon, layers = config
        operators = self._operators(shifts, epsilon)
        if not any(layers):
            return operators.solve(rhs, self._lift), None

        count = len(self._metal)
        sizes = [s.n for s in self._metal]
        multiple = rhs[0].ndim == 2
        drive = torch.cat(rhs[:count])
        jackets = _jacket.eliminate(
            self._metal,
            self._k,
            layers,
            shifts,
            self._order,
            self._mutual_order,
            self._jacket_grams,
            drive=drive if multiple else drive[:, None],
            resistance=tuple(self._reactions.series(s) for s in self._metal),
            pec=self._pec_image,
        )
        b = jackets.excitation if multiple else jackets.excitation[:, 0]
        parts, illumination, residual = jackets.apply(operators).solve(
            (*b.split(sizes), *rhs[count:]), self._lift
        )
        equivalent = torch.cat(parts[:count])
        current, heat = jackets.recover(equivalent if multiple else equivalent[:, None])
        if not multiple:
            current, heat = current[:, 0], heat[:, 0]
        state = _JacketState(jackets.radii, parts[:count], heat)
        physical = (*current.split(sizes), *parts[count:])
        return (physical, illumination, residual), state

    def _excitation(self, shifts, voltage, incident):
        if incident is not None:
            if voltage.any():
                raise ValueError("set voltage=0 when illuminating the antenna with a plane wave")
            if not isinstance(incident, tuple) or len(incident) != 2:
                raise ValueError("incident must be a pair (direction, polarization)")
            waves = (fields.wave(*incident),)
            n, p = waves[0]
            if not p.any():
                raise ValueError("the incident polarization must be nonzero")
            if self._earth is not None:
                self._earth.validate(self._bodies, self._k, shifts)
                waves += (self._earth.reflect(waves[0]),)
                # At exact grazing, the two waves have identical phases.
                eps = self._earth.eps
                if n[2] == 0 and eps != 1 and (eps is not None or p[2] == 0):
                    raise ValueError("reflection cancels the incident wave at grazing incidence")
            return tuple(
                sum(
                    fields.incident(s, self._k, t, *wave, dielectric=i >= len(self._metal))
                    for wave in waves
                )
                for i, (s, t) in enumerate(zip(self._bodies, shifts, strict=True))
            )
        if not voltage.any():
            raise ValueError("a zero voltage needs an incident plane wave")
        rhs = tuple(b @ voltage.reshape(-1) for b in self._drives)
        return rhs + tuple(voltage.new_zeros(2 * s.n) for s in self._solids)

    def admittance_matrix(self, *, epsilon_r=None, shifts=None, jacket=None):
        """Terminal admittance in siemens. Solve all unit drives in one factorization."""
        config = self._configuration(shifts, epsilon_r, jacket)
        rhs = self._drives + tuple(
            self._drives[0].new_zeros((2 * s.n, self._ports)) for s in self._solids
        )
        (parts, _, _), _ = self._solve(config, rhs)
        return ports.measure(self._physical or self._drives, parts)

    def solve_drives(self, voltages, *, epsilon_r=None, shifts=None, jacket=None):
        """Solve several feed combinations at the same placement and frequency.

        Each row gives one peak voltage per port. Return the solutions
        in row order. They share a matrix factorization and report the
        largest relative residual among those drives.
        """
        shape = _shape(voltages, "voltages")
        if len(shape) != 2 or shape[1] != self._ports or not shape[0]:
            raise ValueError(f"expected nonzero rows of {self._ports} finite port voltages")
        config = self._configuration(shifts, epsilon_r, jacket, voltages, columns=shape[0])
        v = _tensor(voltages, "voltages")
        if not torch.isfinite(v).all() or not (v.abs().amax(dim=1) > 0).all():
            raise ValueError(f"expected nonzero rows of {self._ports} finite port voltages")
        rhs = tuple(b @ v.T for b in self._drives)
        rhs += tuple(v.new_zeros((2 * s.n, len(v))) for s in self._solids)
        (parts, excitation, residual), coatings = self._solve(config, rhs)
        return tuple(
            self._result(
                config[0],
                row[0] if self._ports == 1 else row,
                None,
                tuple(x[:, i] for x in parts),
                None if excitation is None else excitation[:, i],
                residual,
                None if coatings is None else coatings.column(i),
            )
            for i, row in enumerate(v)
        )

    def solve(self, *, epsilon_r=None, shifts=None, jacket=None, voltage=1.0, incident=None):
        """Solve at one placement, holding connectivity and drive regions fixed.

        Give peak voltages in port order and one translation in metres per
        body. Order the driven conductors by first appearance, then passive
        metal, then solids. Give permittivities in solid order. Each LayeredBox
        takes consecutive values in increasing coordinate order. Passive
        loss has negative imaginary part under exp(+jωt). For reception
        set voltage=0 and incident=(arrival direction, transverse E in V/m).
        For thin conformal insulation give one Jacket(outer_radius, epsilon_r)
        or None per conductor. By default the full tube is covered. Use
        Jacket.start and Jacket.end for symmetric cuts or Jacket.intervals
        for distances from the first ring. Align all cuts with panel edges.
        The jacket responds to all metal charges.
        Use driven feeds for coated paths.
        """
        voltage = ports.voltage(voltage, self._ports)
        config = self._configuration(shifts, epsilon_r, jacket, voltage, incident)
        if incident is not None and any(config[2]):
            raise ValueError(
                "a jacket requires driven feeds. Direct plane-wave illumination of the insulation is unsupported"
            )
        rhs = self._excitation(config[0], voltage, incident)
        (parts, excitation, residual), coatings = self._solve(config, rhs)
        return self._result(config[0], voltage, incident, parts, excitation, residual, coatings)

    def _result(self, shifts, voltage, incident, parts, excitation, residual, coatings=None):
        current = ports.measure(self._physical or self._drives, parts)
        bodies = []
        for i, (s, t, part) in enumerate(zip(self._bodies, shifts, parts, strict=True)):
            coated = coatings is not None and i < len(self._metal)
            bodies.append(
                Currents(
                    s,
                    t,
                    part[: s.n],
                    part[s.n :] if len(part) > s.n else None,
                    coatings.radii[i] if coated else None,
                )
            )
        losses = torch.stack(
            [self._reactions.heating(s, parts[i]) for i, s in enumerate(self._metal)]
        )
        jackets = torch.zeros_like(losses) if coatings is None else coatings.heat
        received = () if excitation is None else excitation.split([2 * s.n for s in self._solids])
        wave = None if incident is None else fields.wave(*incident)
        solution = self._solution_type(
            self._k,
            tuple(bodies),
            voltage,
            current,
            residual,
            losses,
            jackets,
            received,
            wave,
            self._earth,
            None if coatings is None else coatings.sources,
        )
        # Direct construction and dataclasses.replace cannot inherit the
        # boundary conditions of a different solve.
        object.__setattr__(solution, "_pec_panels", self._pec_panels)
        return solution
