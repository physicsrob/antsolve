# Reconstructing the measurement fixture

The [first comparison](../expanded/README.md) kept unsupported materials
out of the wire models. In the second comparison we kept every measured
value, the two external solver runs and the original Antsolve prediction.
We changed an Antsolve model when we could specify a previously missing
part of the laboratory setup.

The observations were already known. These are **retrospective**
comparisons. A new approximation is judged by the same measured
quantities, even where it increases error. A numerical control checks
the calculation and a physical control checks the assumed apparatus.

## Which calculations changed?

| Experiment | Earlier Antsolve | Updated Antsolve | What the comparison can establish |
|---|---|---|---|
| [Insulated square loop](../roundloops/README.md) | No result | Closed round tube with continuous insulation | One conductance and four susceptance readings, plus a separate zero crossing |
| [Block inside a different loop](../roundloops/README.md) | Flat strip | Closed round tube of the stated diameter | Shifts from the empty loop and admittance at the measured frequencies |
| [Twelve rods](../square/README.md) | Image dipole over an infinite plane | A conducting tube joined to a 1.22 m square sheet | Resistance at the measured resonance, in the paper’s equivalent dipole convention |
| [Monopole on a box](../bond/README.md) | Wire joined to patches over an infinite plane | A tube joined around its rim to the box, which joins a 780 mm sheet | Complex admittance at both mounting positions with the original width of the drive |
| [Dipoles over liquid](../wall/README.md) | Wire over a homogeneous liquid | Round tubes above a 2 mm wall in contact with the liquid | Six impedances and three changes of impedance after replacing the liquid |

The [coaxial feed and disk](../coaxial/README.md) are separate controls.
A disk of equal area changes the ground shape. Resolving the coax changes
the drive too. They cannot isolate a pure screen-size effect on the square.
Keep the NBS Table 1 dimensions for all six Yagis, including the 0.424λ
director on the three-element array. Report the [discrepant drawing](../patterns/README.md)
separately.
The [sphere comparison](../patterns/sphere.md) retains the bare pattern.
The [cube check](../patterns/cube.md) tests how much a centered symmetric
solver could explain, including the cross-polarized null.

Three further tests address physics where the measurements leave some
of the apparatus unspecified.

* [The split dielectric](../split/README.md) uses a shared surface and
  a single location for the two halves. Separate solves with a slit
  would describe a different specimen.
* [The feed boards and the two-wire line](../transitions/README.md)
  measure different observables. Common-mode power at terminated ports
  is distinct from common-mode current along a radiating line. The
  [same-port check](launch.md#does-the-same-port-reflect-the-same-wave)
  detects changes between successive analyzer connections.
* [The tangent-jacket study](../contact/README.md) is a research
  calculation. The general surface solver still requires clearance above
  soil. The wire insulation and soil profile are important unknowns.

## How the errors changed

These are mean absolute errors against the same readings in both
reconstructions. The superscript c marks a control with the material
omitted. Bold marks the smallest comparable error across these four
columns. The [reports](../publication/README.md) rank only the models
printed on the corresponding row.

| Measurement | Readings | NEC-2 | OpenNEC | Earlier Antsolve | Updated Antsolve |
|---|---:|---:|---:|---:|---:|
| Insulated loop, admittance components, mS | 5 | 5.03ᶜ | 1.35 | — | **0.82** |
| Uniform blocks, resonance decrease, percentage points | 2 | 5.45ᶜ | 5.45ᶜ | **0.54** | 0.60 |
| Rods on square screen, equivalent dipole resistance, Ω | 12 | 13.94 | 13.94 | 13.46 | **2.10** |
| Monopole on box, complex admittance, mS | 16 | 14.13 | 14.14 | **4.37** | 4.84 |
| Dipoles above liquid, complex impedance, Ω | 6 | 12.01 | 12.01 | 13.75 | **8.20** |
| Same dipoles, change between liquids, Ω | 3 | 1.14 | 1.14 | 1.37 | **1.11** |

On the box, the offset mount improved while the center mount got
worse. The liquid study relies on an assumed wall permittivity.
The loop zero shifts with the bend radius and drive width. The new
models give ways to investigate these assumptions. The two regressions
remain part of the comparison.

[Testing the feed plane](feed-bounds.md) gives a lower bound on the
remaining discrepancy. Even with independent phase adjustments along
ideal 50 Ω lines, the two 2450 MHz impedances would still miss by at
least about 6.8 and 9.0 Ω. The same study checks an unknown passive
connection shared between the readings in each pair.

## Regenerate the joined table

Run from the repository root. The replay uses the standard library and
no field solves. Each experiment above links to the raw calculations,
the corresponding measurement and the instructions for a new solve.

```sh
python -S -m research.validation.reconstruction.compare > revised.csv
python -S -m research.validation.reconstruction.check
python -S -m unittest research.validation.reconstruction.test_compare
```

For a wider audit of the input files and numerical controls run
`make check-reconstruction-evidence` with Python and NumPy. This
also checks the dissimilar block halves, the feed boards, the
independent disk calculation and the radiation patterns. The
[repeated reflection check](launch.md#replay) uses the full
measurement archive and has its own command.

[compare.py](compare.py) joins by the physical case, including each
measurement's frequency and component. It produces all 487 rows of the
original study. The `previous_default_*` columns retain the previous
prediction, model and error. The `default_*` columns describe the updated
calculation. An empty prediction stays empty when the earlier model could
not represent the object. All columns for measurement, NEC-2, OpenNEC,
the extended kernel and published calculations must be unchanged.

The [additional square-screen calculations](../square/wire.md) supply
the same square dimensions to all three programs. Both original image
dipoles remain in this table. The reports show a separate row for
each ground assumption, using the same twelve measurements.

The [audit](check.py) checks those invariants against the original CSV.
It scores each observation once per observable. For the box, two NEC-5
mesh variants appear on separate rows for each of 16 observations.
Average the magnitude of each complex discrepancy. For a signed change,
subtract the two predictions first and compare that change to the
corresponding difference of measurements. Never average across units.

An omission is a physical control. Neither NEC-2 with a bare wire on the
insulated loop nor either wire solver with a missing block earns a rank
for that material. An extension that takes the actual material properties,
such as OpenNEC's `LD 7` for insulation, qualifies in its own right.
