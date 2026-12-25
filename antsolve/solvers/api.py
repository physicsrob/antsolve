"""Choose a numerical method for either a program or a live physical design."""

from abc import ABC, abstractmethod
from collections.abc import Iterable, Iterator, Mapping
from functools import partial
from numbers import Integral

import torch

from ..api import Run, _simulate
from ..design.mesh import Mesh
from ..design.physical import PerfectGround, Scalar, SeriesLoad, Soil, Voltage, Wire
from ..design.solver import Solution, _GroundModel, _RealInput
from ..kernels.somnec import GroundTable
from ..ngf import SavedGreen
from ..program import _DEFAULT_MAX_ACTIONS
from ..requests import Program
from ..results import GreenResult, Result
from . import accuracy, checkpoint, deck, design, kernels
from .problem import (
    Conditions,
    Prepared,
    Sampling,
    Subdivisions,
    Wires,
    checked_subdivisions,
)


class Solver(ABC):
    __slots__ = ()
    name: str

    @abstractmethod
    def prepare(
        self,
        wires: Wires,
        sampling: Sampling,
        frequency_hz: float | torch.Tensor,
        *,
        conditions: Conditions = Conditions(),
        reuse=None,
        retain=False,
    ) -> Prepared:
        """Internal boundary for preparing one wire operator."""

    def _native_factors(self, subdivisions: Subdivisions) -> bool:
        """Can these cuts use the historical NEC-2 file and operator?"""
        return False

    def read_green(self, data: bytes, *, dialect: str | None = None) -> SavedGreen:
        """Read saved factors for this method. Mesh compatibility is checked on GF."""
        saved = checkpoint.read_green(data, dialect=dialect)
        checkpoint.check_method(self.name, saved)
        return saved

    def solve(
        self,
        wires: Mapping[str, Wire],
        source: Voltage,
        *,
        frequency_hz: _RealInput,
        ground: Soil | PerfectGround | None = None,
        ground_model: _GroundModel | None = None,
        loads: Iterable[SeriesLoad] = (),
        mesh: Mesh | None = None,
        dielectrics: Mapping | None = None,
        max_length_m: Scalar | None = None,
        subdivisions: Subdivisions = 1,
    ) -> Solution:
        """Solve a wire layout at one frequency or a vector of frequencies in Hz.

        Without a mesh the initial ordinary leg limit defaults to 1/40 of
        the shortest wavelength. Supply max_length_m to set a limit in
        metres. An explicit mesh keeps the cuts through dimension changes.
        Cut selection is outside autograd. No mesh search runs here.

        Attach series components to both endpoints of a leg or the drive.
        Choose free space (None), PerfectGround, or homogeneous Soil.
        With Soil, ground_model="reflection" (default) uses the GN 0
        approximation. Use "sommerfeld" for the GN 2 half-space calculation
        at one or more fixed frequencies. Both accept live wire geometry.
        Subdivisions change internal resolution within each reported segment.

        On the default solver, mesh_for(..., round_orders=...) resolves
        current around selected conductors. Pass dielectrics as a mapping
        of names to (closed triangular surface, relative permittivity).
        Either option requires one fixed frequency in free space, no
        lumped loads and subdivisions=1. Keep surface geometry fixed.
        """
        return design.solve(
            self,
            wires,
            source,
            frequency_hz=frequency_hz,
            ground=ground,
            ground_model=ground_model,
            mesh=mesh,
            dielectrics=dielectrics,
            max_length_m=max_length_m,
            subdivisions=checked_subdivisions(subdivisions),
            loads=tuple(loads),
        )

    def execute(
        self,
        program: Program,
        *,
        ground_table: GroundTable | None = None,
        subdivisions: Subdivisions = 1,
    ) -> Iterator[Result | GreenResult]:
        """Execute one already parsed program. Numerical state is local to this iterator."""
        return deck.execute(self, program, ground_table, checked_subdivisions(subdivisions))

    def simulate(
        self,
        data: bytes | str,
        *,
        dialect: str = "free",
        layout: str | None = None,
        ground_table: GroundTable | None = None,
        green: SavedGreen | None = None,
        subdivisions: Subdivisions = 1,
        max_actions: int | None = _DEFAULT_MAX_ACTIONS,
    ) -> Run:
        """Run a NEC-2 deck and collect results, listings and files.

        Free-field input uses the NEC2DX report layout. The fixed-bz
        dialect uses the 1981 layout. A GN 2 calculation generates a
        ground table unless one is supplied or carried in a restart.
        Read a saved WG file with this same method's read_green().
        max_actions limits the entire parsed program, as in parse_program.
        """
        subdivisions = checked_subdivisions(subdivisions)
        if green is not None:
            checkpoint.check_method(self.name, green)
        return _simulate(
            data,
            partial(self.execute, subdivisions=subdivisions),
            dialect,
            layout,
            ground_table,
            green,
            solver=self.name,
            subdivisions=subdivisions,
            max_actions=max_actions,
        )


class NEC2(Solver):
    """Use historical NEC-2 on the input cuts, or collocation on explicit subdivisions."""

    __slots__ = ()
    name = "nec2"

    def _native_factors(self, subdivisions: Subdivisions) -> bool:
        return max(subdivisions) == 1 if isinstance(subdivisions, tuple) else subdivisions == 1

    def prepare(
        self, wires, sampling, frequency_hz, *, conditions=Conditions(), reuse=None, retain=False
    ):
        return kernels.Collocation(
            wires, sampling, frequency_hz, conditions=conditions, reuse=reuse, retain=retain
        )


class DefaultSolver(Solver):
    """Antsolve's default solver for decks, wire designs and surface models.

    Test sinusoidal currents using the Galerkin method. Resolve rims and
    corners locally, integrate analytical boundary terms and include a
    reciprocal correction for the finite wire radius. Reuse a fixed mesh
    for derivatives.

    max_matrix_bytes optionally bounds the largest main dense matrix
    needed for assembly, after end and corner refinement. Peak memory
    also includes factors, temporary arrays and any derivative history.
    """

    __slots__ = ("_max_matrix_bytes",)
    name = "default"

    def __init__(self, *, max_matrix_bytes: int | None = None):
        if max_matrix_bytes is not None and (
            isinstance(max_matrix_bytes, bool)
            or not isinstance(max_matrix_bytes, Integral)
            or max_matrix_bytes < 1
        ):
            raise ValueError("max_matrix_bytes must be a positive integer or None")
        self._max_matrix_bytes = int(max_matrix_bytes) if max_matrix_bytes is not None else None

    def line_parameters(self, first, second, *, spacing, frequency_hz, order=64):
        """Return differential quasi-TEM parameters for two parallel round wires.

        Pass two RoundConductor objects from antsolve.solvers.coated, centre
        spacing in metres and one frequency in Hz. Each PEC wire may have
        its own concentric jacket. The jackets must be separated by air.
        Increase order to resolve angular polarization across a small gap.

        The result includes complex characteristic impedance, propagation
        constant and separate jacket heating per metre. This transverse
        approximation imposes equal and opposite charges. It omits
        longitudinal dispersion, radiation, launches and common current.
        """
        from .coated._section import solve

        return solve(
            first,
            second,
            spacing=spacing,
            frequency_hz=frequency_hz,
            order=order,
            max_matrix_bytes=self._max_matrix_bytes,
        )

    def solve_dipole(
        self,
        *,
        length,
        radius,
        frequency_hz,
        feed,
        jacket=None,
        voltage=1.0,
        level=1,
        limit_bytes=4 * 2**30,
    ):
        """Solve one straight PEC dipole with an optional finite insulating jacket.

        Give the full tip-to-tip length, metal radius in metres, and
        AirGap or VoltageSpan from antsolve.solvers.axial. The dipole is
        centred at the origin along z in free space. The voltage in peak
        volts drives positive z. Use level=2 or 3 to check convergence.

        A separate axisymmetric Maxwell calculation resolves the source,
        rims and material in contact with metal. Differentiate voltage
        and jacket permittivity with geometry and frequency held fixed.
        """
        from .axial._solve import solve

        return solve(
            length=length,
            radius=radius,
            frequency_hz=frequency_hz,
            feed=feed,
            jacket=jacket,
            voltage=voltage,
            level=level,
            limit_bytes=limit_bytes,
            max_matrix_bytes=self._max_matrix_bytes,
        )

    def solve_monopole(
        self,
        *,
        height,
        radius,
        frequency_hz,
        feed,
        screen_radius=None,
        jacket=None,
        voltage=1.0,
        level=1,
        limit_bytes=4 * 2**30,
    ):
        """Solve a vertical PEC rod driven through a coaxial aperture.

        Give the tip height above z=0 and the rod radius in metres.
        Specify a CoaxialFeed and optional Jacket from antsolve.solvers.axial.
        The conducting ground is infinite unless screen_radius gives
        the radius of a thin circular disk. Both suppress exterior cable
        currents. The source sets the total peak TEM voltage at the feed
        reference plane. Results describe the physical monopole.

        Use level=2 or 3 to check convergence. Differentiate voltage and
        jacket permittivity with fixed geometry, feed and frequency.
        """
        from .axial._monopole import solve

        return solve(
            height=height,
            radius=radius,
            frequency_hz=frequency_hz,
            feed=feed,
            screen_radius=screen_radius,
            jacket=jacket,
            voltage=voltage,
            level=level,
            limit_bytes=limit_bytes,
            max_matrix_bytes=self._max_matrix_bytes,
        )

    def prepare_surfaces(
        self,
        port,
        *,
        frequency_hz,
        passive_metals=(),
        sheets=(),
        solid=None,
        solids=(),
        conductivity=None,
        ground=None,
        ground_order=10,
        order=12,
        mutual_order=6,
        modes=None,
        limit_bytes=4 * 2**30,
    ):
        """Prepare fixed surface meshes for repeated drives or placements.

        Give one Port or a sequence in terminal order. Ports sharing
        a conductor use the same surface object. Add unconnected tubes
        and sheets through passive_metals and closed dielectric boundaries
        through solids. The earlier sheets and solid keywords remain valid.
        A LayeredBox has one exterior boundary and shared internal faces.
        Use a single mesh for metal joints, such as a bonded_rod port
        or the ports on a TubeAssembly.

        For assemblies above z=0 use Soil, PerfectGround or LayeredGround
        with slabs ordered from the air down to the substrate. Increase
        ground_order from 10 toward 24 to check the reflected interaction.

        For a round first tube, modes can give one maximum angular
        order per path section. Order 0 keeps only the net axial
        current, without hoop current. For a faceted first tube, use
        modes=(sides, highest angular order). Both
        dense memory limits apply before any such reduction.
        Pass jacket= to the prepared system's solve method to vary
        conformal insulation on round conductors.
        """
        from .joint.solve import SurfaceSystem

        passive_metals = tuple(passive_metals)
        sheets = tuple(sheets)
        if sheets and passive_metals:
            raise ValueError("give either passive_metals or sheets")
        return SurfaceSystem(
            port,
            frequency_hz=frequency_hz,
            sheets=passive_metals or sheets,
            solid=solid,
            solids=solids,
            conductivity=conductivity,
            ground=ground,
            ground_order=ground_order,
            order=order,
            mutual_order=mutual_order,
            modes=modes,
            limit_bytes=limit_bytes,
            max_matrix_bytes=self._max_matrix_bytes,
        )

    def solve_surfaces(
        self,
        port,
        *,
        frequency_hz,
        passive_metals=(),
        sheets=(),
        solid=None,
        solids=(),
        conductivity=None,
        ground=None,
        ground_order=10,
        epsilon_r=None,
        jacket=None,
        shifts=None,
        voltage=1.0,
        incident=None,
        order=12,
        mutual_order=6,
        modes=None,
        limit_bytes=4 * 2**30,
    ):
        """Solve metal conductors and finite dielectric solids together.

        Use antsolve.solvers.joint to construct the meshes. Give one rigid
        translation in metres per body in driven, passive, solids order.
        Give peak voltages per port. Supply epsilon_r in solid order,
        expanding each LayeredBox into its slabs in increasing coordinate
        order. Use negative imaginary parts for loss. One translation
        moves the complete block. For round wires supply fixed conductivity
        in S/m per conductor, using None for perfect metal. For thin
        insulation give a Jacket or None per conductor. Align sleeve cuts
        with panel boundaries before solving. Differentiate translations,
        jacket outer radii, permittivities and voltage amplitudes on the
        fixed mesh. Jackets require driven ports. For reception
        on bare conductors use voltage=0 and supply
        incident=(arrival direction, transverse electric field in V/m).
        Ground is optional for assemblies strictly above the plane.
        Use Soil, PerfectGround or LayeredGround. power_split() measures
        total ground flux through the top interface at z=0.

        This opt-in CPU reference requires a C++17 compiler on first use.
        The ordinary wire solve and deck interface are independent.
        """
        system = self.prepare_surfaces(
            port,
            frequency_hz=frequency_hz,
            passive_metals=passive_metals,
            sheets=sheets,
            solid=solid,
            solids=solids,
            conductivity=conductivity,
            ground=ground,
            ground_order=ground_order,
            order=order,
            mutual_order=mutual_order,
            modes=modes,
            limit_bytes=limit_bytes,
        )
        return system.solve(
            epsilon_r=epsilon_r, jacket=jacket, shifts=shifts, voltage=voltage, incident=incident
        )

    def prepare(
        self, wires, sampling, frequency_hz, *, conditions=Conditions(), reuse=None, retain=False
    ):
        accuracy.check(wires, conditions)
        return kernels.Integrated(
            wires,
            sampling,
            frequency_hz,
            conditions=conditions,
            reuse=reuse,
            retain=retain,
            max_matrix_bytes=self._max_matrix_bytes,
        )


# Preserve the original constructor and isinstance checks. This is one
# solver, with one checkpoint identity, through either spelling.
Galerkin = DefaultSolver
