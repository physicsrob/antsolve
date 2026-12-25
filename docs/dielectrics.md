# Place a dielectric beside an antenna

An 80 mm block fits between a half-wave dipole and a square reflector.
Where should it sit to add 4.50 Ω of feed reactance? The current on the
reflector changes when the block moves. That changes the field driving
both the block and the wire. Antsolve solves for all three together.

![The first gradient step overshoots. Two corrections reach the target after 6.55 mm of travel.](figures/place_block.svg)

This is an **opt-in surface calculation in Python**. Use it for small,
separated objects in air. For a [finite wall and ground options](feeder-site.md)
see the ladder-line examples. It requires NumPy, PyTorch and a C++17
compiler on Linux or macOS. The ordinary [wire interface](design.md) and
[NEC-2 inputs](backend.md) have no compiler requirement.

For conductors with circular bends, several feeds, copper loss or a
second block, see [nearby conductors and materials](assemblies.md).

## Measure the effect of moving the block

Run the following snippets in order with Antsolve installed. All coordinates
and dimensions are in metres. Here the wire runs along z, the reflector
is parallel to the yz plane, and positive x moves the block toward the wire.
The frequency is fixed by the one-metre wavelength test case.

```python
import torch
from antsolve import DefaultSolver
from antsolve.solvers.joint import cube, dipole, sheet

feed = dipole((0, 0, -0.25), (0, 0, 0.25), radius=0.001, span=0.5 / 21)
plate = sheet((-0.15, 0, 0), side=0.50, cells=12)
center = (-0.075, 0.025, 0.155)
block = cube(center, side=0.08, divisions=4)
system = DefaultSolver().prepare_surfaces(
    feed, frequency_hz=299_792_458, sheets=(plate,), solid=block
)
bare = system.without_solid().solve()
```

`without_solid()` removes the interface completely. The two calculations
share their conductor meshes, voltage span and fixed metal interactions.
Subtract their complex impedances to isolate the change due to the block.

```python
mm = torch.tensor(0.0, dtype=torch.float64, requires_grad=True)
shifts = [(0, 0, 0), (0, 0, 0), (mm / 1000, 0, 0)]
loaded = system.solve(epsilon_r=2.0, shifts=shifts)
added = (loaded.impedance - bare.impedance).imag
(slope,) = torch.autograd.grad(added, mm)
print(f"{added.item():.4f} Ω, {slope.item():.4f} Ω/mm")
```

The block adds **3.7778 Ω** at the starting point. The slope of
**0.0921 Ω/mm** suggests moving it 7.84 mm. That overshoots, because
the slope increases as the block approaches the wire.
[Run the search](../examples/place_block.py) with `python examples/place_block.py`
from the source directory. It evaluates the gradient again at each step.

| Travel toward the wire | Added reactance | Local slope |
| ---: | ---: | ---: |
| 0 mm | 3.778 Ω | 0.0921 Ω/mm |
| 7.84 mm | 4.677 Ω | 0.1421 Ω/mm |
| 6.60 mm | 4.506 Ω | 0.1320 Ω/mm |
| 6.55 mm | 4.500 Ω | 0.1317 Ω/mm |

The dashed lines show the local slope at each step. Hold the last
position fixed. A finer surface mesh gives **4.486 Ω**. An independent
calculation with 13,824 volume cells inside the block gives **4.478 Ω**.
Both meet the target of 4.50 ± 0.05 Ω. They share the same idealized
source. The [study](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/joint/README.md) separates the
optimization tolerance, the mesh changes and the disagreement between
methods. The [current measurements](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/joint/rotation/README.md)
include a check that rotating the apparatus preserves the result.

## Account for the power

Change the block to a lossy material at the starting position. With
peak phasors and $e^{+j\omega t}$, a passive dielectric has a **negative**
imaginary part of relative permittivity. Use a box in air enclosing only
the block to check how much power it absorbs.

```python
lossy = system.solve(epsilon_r=2 - 0.2j)
feed_w = lossy.accepted_power
radiated_w = lossy.radiated_power()
heat_w = lossy.absorbed_power()
inward_w = lossy.inward_flux(center, half=0.051, order=16)
print("Heat and inward power in µW", (1e6 * heat_w).item(), (1e6 * inward_w).item())
print("Fraction unaccounted for", ((feed_w - radiated_w - heat_w) / feed_w).item())
```

The port supplies $\mathrm{Re}(V^*I)/2$. The radiation calculation adds
complex amplitudes before integrating intensity over the sphere.
Heat comes from the work of the field incident on the dielectric less
the power scattered by the dielectric alone. The flux calculation
independently integrates the real Poynting vector on six faces. Positive
flux points inward. A box enclosing the driven antenna alone would
usually give a negative reading.

Compare the last two power measurements as you increase quadrature
orders. A closed power budget can coexist with a wrong current
distribution. Also refine the meshes and compare the measurements
that drive the design. Retain small signed lossless residuals when
the inferred heating is comparable to numerical error.

## What the calculation represents

- `dipole(start, end, radius, span, around=8, level=1)` builds an open
  conducting tube. Its polygon vertices lie on the requested circle.
  A voltage rise toward `end` acts uniformly over the central `span`
  of uninterrupted metal. The port measures the mean axial current over
  that same span. This ideal source has no physical feed gap or connector.
- `sheet(center, side, cells)` builds an open square conductor with
  finer spacing near its edges. Add separate conductors through
  `passive_metals`. The earlier `sheets` keyword works too.
  `cube(center, side, divisions)` or `sphere(center, radius, level)`
  gives the outward surface of one homogeneous, isotropic, nonmagnetic
  dielectric. Use `box(center, size, divisions)` for a rectangular solid
  with a separate length and number of mesh cuts along each axis.
- For custom shapes, `surface(points, triangles, closed=False)` takes
  vertices and zero-based triangle indices. Give each connected piece
  its own surface. Orient triangles consistently and use `closed=True`
  with outward normals for a solid. A custom `Port(surface, drive)`
  specifies a real three-component electric field per triangle, in V/m
  per volt. The same weights test the port current.
- Leave air between separate bodies. The surface solver rejects
  intersections, metal inside a dielectric and invalid meshes. For metal
  contact use one shared mesh as in the [bonded rod](bond.md) or
  [tube junctions](tube-junctions.md). Smooth wire loops can use
  `closed=True`. This example assumes clearance above ground and
  excludes cavities and lumped networks.
  Use a [thin jacket on a round tube](insulated-doublet.md) or
  [the straight dipole](insulation.md) for insulation touching metal.
  Use `solids` to give each separated dielectric its own boundary and `epsilon_r`
  to supply their relative permittivities in order.
  The ordinary deck's [patch model](surfaces.md) is separate.

## Solve and sample

For a single configuration, `DefaultSolver().solve_surfaces(feed, frequency_hz=...,
sheets=..., solid=..., epsilon_r=...)` prepares and solves in one call.
Use `prepare_surfaces` to vary voltage, incidence, translations or
permittivity at one frequency. The default drive is 1 V peak. Each
`solve` computes fresh currents. `shifts` gives one translation per
body in the order driven conductors, passive metals, solids.

| Measurement | Convention |
| --- | --- |
| `current`, `voltage`, `impedance` | Peak A, peak V and Ω at the driven port |
| `far_field(directions)` | Complex Cartesian $r e^{jkr} E$ in V for each unit vector, referred to the original global origin |
| `near_field(points)` | Exterior Cartesian E in V/m and H in A/m at each point in metres |
| `accepted_power`, `radiated_power()`, `absorbed_power()`, `inward_flux(center, half)` | Time-averaged W |
| `relative_residual` | Relative residual of the tested linear system, including any angular restriction |

Pass an array of shape `(N, 3)` to either field method. For reception
use `system.solve(epsilon_r=2.0, voltage=0, incident=((1, 0, 0), (0, 0, 1)))`.
The wave arrives from +x with a z-directed field of 1 V/m at the origin.
The port is shorted. Read its current. The two field methods return the
field of the induced currents. `inward_flux` also includes the incident wave.

PyTorch supports first derivatives with respect to rigid translations,
drive amplitudes and bulk permittivity at fixed connectivity. Use double precision on
the CPU. The gradient includes the new currents and the phase of each
moving radiator. Exterior near fields and local flux are forward
diagnostics. Evaluate them inside `torch.no_grad()` on a differentiable
solution. Arbitrary vertex changes, frequency derivatives and second
derivatives of the operators are outside this path.

## Check resolution before trusting a gradient

1. Hold the physical source span fixed. Increase `level` along the tube,
   `around` on its circumference, `cells` on the plate and `divisions`
   on the block separately. Compare the value **and the slope**.
2. Vary integration independently. `order` (default 12, range 4–64
   for flat facets, 4–20 when round tubes are present)
   controls self interactions near singularities. `mutual_order`
   (default 6, range 5–16) controls interactions between bodies. The
   power methods have their own `order`.
3. The default leaves every triangle edge current free on shared edges.
   On the first driven faceted tube
   `modes=(around, m)` keeps angular harmonics through order `m` on
   the same metal. Even the full order `around // 2` cannot remove
   the [polygon error in a narrow gap](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/experiments/joint/wire_modes/README.md).
   Use [round_dipole](assemblies.md#two-feeds-on-close-wires) for a
   straight cylinder with a circular cross section.

The solver uses a dense complex128 matrix. `system.unknowns` counts
one coefficient per shared metal triangle edge, two per dielectric edge
and the angular and axial current coefficients on each round tube,
before any faceted reduction. The separate polarization solve for
wire jackets adds to the memory estimate while leaving this count
unchanged. `limit_bytes` defaults to a 4 GiB estimate for
one assembly and solve. Live derivatives require more workspace. The
estimate excludes library memory, field sampling and other retained
solutions. `DefaultSolver(max_matrix_bytes=...)` separately caps a single
matrix. Use small test meshes first.

The reference uses the wire benchmarks' constants, with a wave speed
of 299.8 Mm/s and free-space impedance of 376.73 Ω. The starting mesh in
this example has 1,600 unknowns. The finer placement check uses 3,892.
Use additional refinements for electrically large panels and
short wavelengths inside the dielectric. The self quadrature order
controls the near-singular part of the integral. It leaves the smooth
integration rule fixed.

The first use of each native kernel compiles the packaged C++17 source
in a private temporary directory. Set `CXX` to the compiler executable
if `c++` is unavailable. No external field solver or research files are
needed. This reference interface can evolve independently of the shared
[wire and deck solver contract](solver-interface.md).
