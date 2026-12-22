# What can conservation laws tell us about a mesh?

**The doublet radiates 22.82% more power than its feed supplies.** Two closed
spheres and a far-field integral all see the excess. Yet this same doublet has
the smallest relative curl discrepancies in the air samples below. Keep those
checks for the field evaluator. For localization, use
[regional power and the conductor boundary condition](../log.md#local-power-balance-at-the-feeder-bends).

[These five fixtures](fixtures.py) have a single 1 V peak voltage source on
perfectly conducting wires in free space, with no loads. [The experiment](laws.py)
solves each **original mesh once**. Only the integration samples change. All
projections use the same solved currents. Agreement across projections can
expose a problem with the feed balance but cannot certify those currents.

## Power leaving the antenna

With peak phasors and `exp(+jωt)`, set `S = E × H* / 2`. For these antennas,
[the real power theorem](https://assets.cambridge.org/97805214/31071/excerpt/9780521431071_excerpt.pdf#page=5)
and the outgoing far-field relation give

```text
Pdrive = Re(V I*)/2 = ∮ Re(S) · n dA = ∫ (|rEθ|² + |rEφ|²) dΩ / (2η)
```

Use outward normals and the current into the antenna. [The reported radiated
power](../../../antsolve/results.py) already subtracts losses from accepted
power. Comparing that number with accepted power is vacuous here. Instead,
integrate Cartesian [near fields](../../../antsolve/kernels/near.py) on spheres of
radii 0.5λ and 0.6λ centered on the wire bounding box, plus the unrounded
[far field](../ladder.py) over all directions. Each integral uses order *n*
Gauss–Legendre in cos θ and 2*n* equally spaced azimuths. The spheres use
a half-step azimuth offset. All surfaces clear the metal and stay inside
the near-field kernel's one-wavelength distance cutoff for every segment.

| Fixture | Drive (µW) | Far (µW) | Far − drive (µW) | Far / drive | Largest absolute sphere − far difference (pW) |
|---|---:|---:|---:|---:|---:|
| half | 4464.659 | 4461.093 | −3.565 | 99.9201% | 13.8 |
| bend | 9467.712 | 9121.365 | −346.347 | 96.3418% | 7.98 |
| parallel_lines | 2205.814 | 2203.948 | −1.867 | 99.9154% | 3.39 |
| doublet | 108.070 | 132.735 | +24.665 | 122.8233% | 0.379 |
| yagi | 4623.247 | 4619.102 | −4.145 | 99.9103% | 132.5 |

[Order 12 to 24](evidence/laws-power.csv) changed any one integral by at most
1.93 nW. The table uses order 24. These differences measure sensitivity to
sampling, with no bound on shared model error. For lossy systems include
absorbed power. Ground, illumination or additional sources require their own
boundaries and power terms. A net balance can hide opposing local errors.

## Maxwell equations in an empty cube

Center a cube of side `L = λ/32` at the feed center plus `L(1,2,1)`, clear
of all metal. Apply [Maxwell's equations, §2.3](https://ocw.mit.edu/courses/6-013-electromagnetics-and-applications-spring-2009/5d9f5c06b6e82844f59979eeb093388c_MIT6_013S09_chap02.pdf#page=11)
to each oriented face with its right-handed loop. Use `ωμ = kη` and
`ωε = k/η` with the solver's [wavenumber and impedance](../../../antsolve/kernels/profile.py).

```text
∮ E · dl + j kη ∫ H · n dA = 0         ∮ H · dl − j k/η ∫ E · n dA = 0
∮ S · n dA = j [k/(2η) ∫ |E|² dV − kη/2 ∫ |H|² dV]    (whole cube)
```

The [air measurements](evidence/laws-air.csv) use orders 4, 8 and 16 on every
axis of the edges, faces and volume. Each curl residual is the norm of the six
complex discrepancies. The adjacent column gives the norm of the corresponding
surface term. At order 16 the doublet gives ratios of 1.89×10⁻⁷ (Faraday)
and 1.22×10⁻⁶ (Ampère). Across all five, the largest absolute net real power
was 4.10×10⁻¹¹ W. Imaginary flux **need not vanish**. The parallel wires give
−80.017 µvar, within 1.1×10⁻¹¹ var of the [volume prediction, Eq. 1.17](https://assets.cambridge.org/97805214/31071/excerpt/9780521431071_excerpt.pdf#page=6).

The closed electric and magnetic fluxes must vanish here too. They follow
from summing the face equations because shared edges cancel. In homogeneous
air, even incorrect antenna currents can produce locally consistent fields.
A violation calls for checks of sampling, kernel accuracy, units and phase.

## Ampère's law where a wire crosses the surface

For a transverse disk centered on an undriven segment, orient the normal
along the wire. For PEC radius *a* and outer radius *R*, the enclosed
conduction current is

```text
I = ∮ H · dl − j k/η ∫[a < ρ < R] E · n dA
```

The omitted interior has zero electric field in a perfect conductor. Check
against the complex segment-center current on [11 sections](evidence/laws-cuts.csv)
at 2 and 4 mm, excluding other wires and junctions. Use *n* radial
Gauss–Legendre nodes and 2*n* midpoint azimuths. A 4 mm disk on parallel wire
1, segment 10 gives relative discrepancies of 6.44×10⁻⁴, 1.82×10⁻⁶ and
1.38×10⁻⁶ at orders 4, 8 and 16. Coarse sampling alone can dominate.
At order 16 the largest discrepancy on the doublet is 3.03 nA. The field
projection shares the line current, and the thin-wire approximation does
not resolve a finite cylinder's interior. A residual can include both that
approximation and field integration error. Retain absolute values near
current nodes.

## Which checks supply independent information?

- **Charge.** In a finite volume, outward conduction current equals
  `−jω Q` [by continuity, §2.1](https://ocw.mit.edu/courses/6-013-electromagnetics-and-applications-spring-2009/5d9f5c06b6e82844f59979eeb093388c_MIT6_013S09_chap02.pdf#page=3).
  The [center line charge](../../../antsolve/kernels/near.py) comes directly
  from the sine coefficient in the [current basis](../../../research/numerics.md).
  Differentiating that same current merely reproduces the definition.
  A separate experiment could integrate `D` over a closed surface and
  compare `−jω ∮ D · n dA` with currents leaving through every wire cut.
- **Reciprocity.** For linear reciprocal materials and consistently oriented,
  normalized ports, [transfer admittances agree](https://jontallen.ece.illinois.edu/Public/BOOKS/Balanis-AntennaTheoryAnalysis_Design3rdEd.05.pdf#page=161)
  as complex numbers. Drive each port in turn with all other port voltages
  zero, holding geometry and frequency fixed. Compare `Y12` with `Y21`
  without conjugation. Each fixture has only one port. Symmetry of that
  scalar is automatic, and symmetry of the collocation matrix is unnecessary.
- **Conductor surface.** Away from sources, the total tangential electric
  field vanishes on a PEC. Test both tangential directions between the
  solver's collocation points. Zero normal real power alone cannot establish
  this boundary condition.

## Reproduce

From the repository root, allow about 15–20 seconds on one CPU for the study.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
.venv/bin/python -m unittest tests.test_mesh_laws
.venv/bin/python -m compatibility.validation.mesh.laws .build/laws
```

[Analytic controls](../../../tests/test_mesh_laws.py) check outward flux,
an oblique plane wave with and without a reversed magnetic field, reactive
flux in a standing wave and a disk with nonzero displacement current.
The CSVs preserve signed powers, complex current components and absolute
residuals. Order changes probe integration sensitivity. They supply neither
a physical error tolerance nor a rule for splitting wires.
