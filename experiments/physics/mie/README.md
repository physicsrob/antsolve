# A dielectric sphere as an independent antenna load

A dielectric sphere can test **both directions of coupling** between a wire and a solid. In the close case here, holding the wire current fixed misses 3.47% of the complex impedance change. Keeping only mirror-symmetric currents misses 1.71%. Halving the number of wire modes changes the coupled answer by 0.0059%.

This is an independent reference for [the dielectric boundary proposal](../../../research/physics/dielectric-boundaries.md). The sphere has an analytical scattering solution. The wire uses the [spectral open-tube reference](../../galerkin/reference.md), extended to allow asymmetric currents. No NEC, dielectric mesh or fitted material parameter enters the calculation.

## Two wire tests

Start from the [common experiment without its plate](../../../research/physics/first-experiment.md#fix-the-experiment). Replace the cube by its inscribed sphere, radius 40 mm, centered at $(x_c,25,155)$ mm. Slide the sphere toward the wire for the second test. Positive $x_c$ motion reduces the gap in both configurations.

| Center x (mm) | Air gap (mm) | Relative permittivity | ΔZ at feed (Ω) | ∂Z/∂x_c (Ω/m) |
| ---: | ---: | ---: | ---: | ---: |
| −75 | 38.057 | 2 | 0.25050 + j0.94541 | 5.19 + j36.26 |
| −75 | 38.057 | 4 − j0.2 | 0.57943 + j1.89229 | 13.15 + j72.76 |
| −45 | 10.478 | 4 − j0.2 | 1.3988 + j7.2856 | 60.8 + j423.7 |

The tube is PEC, open at both ends, radius 1 mm, from −250 to 250 mm on the z axis. A uniform axial drive supplies a 1 V peak rise across the middle $0.5/21$ m of continuous metal. The port current is its axial average there. Use 299.792458 MHz, $k=6.283185308 f/(299.8\,\mathrm{MHz})$ in rad/m and $\eta=376.73$ Ω. Subtract the bare impedance at the **same** wire resolution. Power tables rescale the solution to 1 A peak feed current.

**Use the closer sphere to test feedback.** At the original position a 1% tolerance permits the 0.40% error from freezing wire current. For a candidate using the same current model, aim first for 1% in the close-case complex shift. Refine the wire and dielectric independently. Then test the derivatives and power separately. The [full tables](evidence.md) include the controls and observed refinement changes.

## A simpler test without a wire

Set $k=10$ rad/m, $\eta=376.73$ Ω, sphere radius 0.1 m, center at the origin and source at $(0,0,0.2)$ m. Use peak $e^{+j\omega t}$ phasors and a unit electric current moment in A·m. Test the negative scattered electric field along the same direction. The source and receiver move together for the distance derivative.

~~~python
from experiments.physics.mie import self_slopes

z, dz_dd, dz_deps = self_slopes(10., .1, .2, 4 - .2j, order=64)
~~~

Each array gives radial (+z) then tangential (+x). Their units are Ω/m², Ω/m³ and Ω/m² respectively. The [point targets](evidence.md#point-moments-at-twice-the-sphere-radius) include both material cases. A negative tangential resistance **change** is physical here. Add the free-space radiation resistance per squared length $\eta k^2/(6\pi)$ before checking passivity. The function `reaction` accepts any array of exterior positions and real directions, including coincident test and source points.

## Checks and limits

[The derivation](formulation.md) describes the scaled multipoles, translation and material derivatives, and power checks. A separate unscaled interface solve obtains interior fields. At the original lossy sphere these predict 0.04336 W of absorption by both inward flux and a volume integral. Integrated far radiation is 42.75292 W. Their sum agrees with input within $10^{-12}$ W. This checks consistency within the assumed model. Wire resolution still affects the impedance.

Keep a positive gap. The [convergence study](evidence.md#closing-the-air-gap) shows 64 degrees miss 53% of the loading and 74% of its distance slope at a gap of 2% of the sphere radius. Explicitly increase `order` until the quantity of interest settles. The code bounds $ka$ by 20, $kr$ and $|\sqrt{\epsilon_r}ka|$ by 40. The reference covers homogeneous isotropic nonmagnetic dielectrics in free space. Wire current is axial and uniform around each ring. An independent conductor surface solution would be needed to assess azimuthal current redistribution. A cube still needs its own edge and corner tests.

## Next comparison

A moderate next step is to integrate the same outgoing waves against [Modern’s sinusoidal wire tests](../../../necneo/solvers/kernels.py#L546) in a test harness. Compare the resulting complex matrix with the dielectric solver’s wire correction on identical tests before solving for a feed current. A mismatch there isolates coupling or dielectric discretization. Agreement there followed by a feed mismatch points toward the wire basis, source span or solve. Matching the physical reference becomes harder at small gaps, where the assumed azimuthally uniform current needs a separate check.

## Reproduce

Run from the repository root with NumPy and SciPy. All numbers come from these calculations.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.mie.checks
python -m experiments.physics.mie.study > /tmp/mie-evidence.md
~~~
