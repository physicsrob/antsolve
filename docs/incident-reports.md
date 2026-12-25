# Plane waves and receiving patterns

An `EX 1`, `EX 2` or `EX 3` plane wave illuminates the antenna without
a voltage source. Look for induced currents, scattered fields or a
receiving pattern. There is no feed impedance.

## Plane-wave excitation

On `EX`, I2 and I3 set the counts in θ and φ. A zero means one
outside `PT 2`. Set I4 to zero. F1–F3 specify θ, φ and
polarization angle η in degrees. F4 and F5 give the angular steps and
F6 gives the axial ratio. The first direction points **toward** the
source. A wave arriving from directly overhead has θ = 0° and travels
downward.

Let **w** point along propagation, opposite the radial unit vector at (θ, φ). Let **p** = cos(η) **e**θ + sin(η) **e**φ and **q** = **w** × **p**. The incident electric polarization is **p** + a **q**. The magnetic polarization is **q** − a **p**.

| EX kind | Polarization | a |
| --- | --- | --- |
| 1 | Linear | 0, independent of F6 |
| 2 | Right-handed | −j F6 |
| 3 | Left-handed | +j F6 |

Set F6 to zero for `EX 1`. A value of 1 leaves the incident field
and currents unchanged but halves the reported scattering power
ratio, reducing levels above the reporting floor by 3.01 dB.

In compatibility mode each center **r** receives the factor exp(−j 6.283185308 **w** · **r**). A wire equation uses the negative electric field along the wire. A patch equation uses the magnetic field in the signed T2 then T1 directions. The [mixed matrix](../antsolve/kernels/mixed.py) stores the opposite of those directions in `surface.tests`. ETMNS scales the magnetic polarization by its independent admittance 2.654420938 × 10⁻³ S. No patch area factor enters the excitation. The default solver integrates the wire excitation along the test functions and retains the magnetic patch equations.

For perfect ground both reflection coefficients are −1. Ordinary finite ground and Sommerfeld ground use identical incident-wave reflection coefficients. The reflected wave reverses its vertical propagation component. The reflected magnetic polarization interchanges the horizontal and vertical coefficients and reverses the image sign relative to the electric polarization. A [Sommerfeld table](somnec.md) affects the interaction matrix separately.

For a direct check of the excitation vector from the repository root,
use the [three wire directions and one patch](../tests/test_incident_kernel.py)
at the phase origin. Centres use wavelengths. The field routine takes
one direction at a time and returns `N + 2M` complex entries for `N`
segments and `M` patches.

```python
from antsolve.kernels.incident import PlaneWave, plane_rhs
from tests.test_incident_kernel import axes

geometry, surface = axes()
wave = PlaneWave(kind=2, theta=32, phi=70, eta=17, axial_ratio=0.45)
rhs = plane_rhs(wave, geometry, surface, ground=0, soil=(13, 0.005))
assert rhs.shape == (5,)
```

## What a solution contains

Each 107-column excitation row gives θ, φ, η, polarization (LINEAR,
RIGHT or LEFT) and axial ratio. A new direction gets new wire and
[patch currents](surfaces.md). Observations of the same excitation can
share one solution. For example, [the first Delaware deck](../tests/fixtures/public/udel-patch01.nec)
prints an `NE` grid and then an `RP` grid.

Frequency varies slowest, then incident φ, then incident θ. At each
incidence the `RP` observation grid varies θ fastest. Cartesian `NE` and
`NH` grids vary X fastest. For example,
`FR 0 2 0 0 200 10` with `EX 3 2 2 0 10 30 20 5 10 .5` and
`RP 0 1 1 0 30` gives eight solutions, each with one observation.

## Receiving summaries

To record a receiving pattern at one wire segment, select the tag and
segment with `PT 2` and run one `EX` grid with a plain `XQ`. Use one
frequency and positive counts giving at most 200 waves. Leave out
patches, charge and field requests. Read the peak current, normalized
magnitudes and dB values in incident-angle order.

## Evidence

The [historical listing checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/docs/incident-reports.md) used these counts
for each Fortran reader. These are table sizes. For numerical agreement
see the [compatibility results](qualification.md).

| Public input | Incidences | Wire currents | Patch currents | NE rows | RP rows |
| --- | ---: | ---: | ---: | ---: | ---: |
| [udel-patch01](../tests/fixtures/public/udel-patch01.nec) | 1 | 0 | 54 | 81 | 703 |
| [udel-patch02](../tests/fixtures/public/udel-patch02.nec) | 3 | 0 | 24 | 0 | 2,109 |
| [udel-patch03](../tests/fixtures/public/udel-patch03.nec) | 1 | 0 | 17 | 0 | 703 |
| [guide07-08](../tests/fixtures/public/guide07-08.nec) | 6 | 118 | 0 | 0 | 44 |

```sh
python -m unittest tests.test_incident_kernel tests.test_incident tests.test_listing_controls
```
