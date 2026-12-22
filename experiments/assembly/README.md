# What changes when we move the support or add another block?

A 12 m metal tube runs parallel to a 7.1 MHz ladder line. At 50 mm of
clearance, the change in feed impedance is less than a tenth of a
percent. Moving the tube to **4.44 mm** from the nearer wire brings
the predicted change to **5%**. The first simulation missed the crossing.
Resolving how the current varies *around the support* made the difference.

A second test puts **two dielectric blocks** in front of a dipole.
Adding their separate effects misses a 0.094 Ω contribution. We can
distinguish scattering from one block to the other from the feedback
through the antenna. A volume calculation checks that distinction.

[Try the Python examples](../../docs/assemblies.md) ·
[Comparison rules](protocol.md) · [Reproduce the predictions](reproduce.md)

These are calculations in free space with specified voltage spans on
continuous conductors. All have an independent numerical comparison for
perfect metal. The copper estimates have separate tests of the local
material law. No measured antennas enter these comparisons.

## Close wires

First test the length scale that caused trouble for a
[polygonal model](../joint/wire_modes/README.md). Two parallel,
40 mm long tubes have a radius of 1 mm and a 0.2 mm air gap. Drive
the central 4 mm of each with 1 V peak at 1.8 GHz. Vary the spacing at
fixed voltage. Compare the complex current and its derivative on each
tube against a [Fourier–Bessel calculation](wirecheck/README.md#two-wires-02-mm-apart).
Its basis extends the full length of the wire. Antsolve uses local panels
along the tube with both axial and hoop current.

| Drives | First current, mA | Spacing derivative, A/m | Derivative discrepancy |
| --- | ---: | ---: | ---: |
| Equal | 0.16330 + j2.46060 | 0.02727 + j0.21646 | 0.362% |
| Opposite | 0.001031 + j17.58037 | 0.000635 − j41.06090 | 0.182% |

The previous opposite-drive derivative discrepancy was **29.08%**.
The largest last change from axial mesh, angular order or quadrature
on the circular control is 0.212% across all the tested observables.
We use up to angular order 9. Holding the cross section fixed while
adding panels along the wire tests only part of the error.

For a second test we reserved a 0.34 mm gap and added the drive
$(1,-0.4+0.7j)$ V. We committed [the predictions](predictions/reservedpair-fine.csv)
at `cebbd38` before exchanging [the reference](wirecheck/pair-reserved.csv).
The largest discrepancy across both polarizations taken together,
terminal currents, their spacing slopes, work and radiation was 0.215%.
[Replay both spacings](check_pairs.py).

### Where the power goes

At the original 0.2 mm gap, switch to copper at 58 MS/m. The two
excitations have the same applied voltage magnitudes.

| Drives | Feed work, µW | Radiation, µW | Heat in both conductors, µW |
| --- | ---: | ---: | ---: |
| Equal | 163.537 | 163.332 | 0.205 |
| Opposite | 21.919 | 1.043 | 20.877 |

The [power test](ports/README.md) builds the Hermitian part of the
admittance, the coherent radiation integral and each heat integral
from unit excitations. Comparing their quadratic forms checks **every**
complex voltage vector. The worst fractional imbalance was below
$2\times10^{-11}$ for all three pairs. Removing just the off-diagonal
terms of the radiation form leaves both single-port tests unchanged
and produces an imbalance of **78.7 times accepted power** on the
perfect-metal control. A direct solve also checks the weakest mode.

For [copper](predictions/copper-fine.csv), 95.2% of the accepted power
heats the conductors under opposite drives. The derivative of total
heating is −142.5 µW/mm at constant voltage. Changing the mesh or
integration moves any copper comparison by at most 0.290%. In a
[separate two-dimensional diffusion test](loss/README.md), the angular
expansion resolves the loss at a 0.2 mm gap, but misses its spacing
derivative by 53% at a 20 µm gap. Material penetration at open ends,
thin walls and tight bends needs more evidence.

## Ladder line

[Trace the conductor](../../examples/feeder_clearance.py) from one tip
of a doublet to the other. The top bends have a 10 mm centerline radius
and the two turns at the bottom have a 5 mm radius. Apply 1 V along
the 40 mm horizontal span between the bottom turns. The 2 mm wires
of the feed line are 50 mm apart on center. Measure ring currents
at $z=8$ m, both in the positive $z$ direction. For the positive-$y$
leg first, let $C=(I_++I_-)/2$ and $D=(I_+-I_-)/2$.

| Arm reaches, m | Feed impedance, Ω | C, µA | D, µA |
| --- | ---: | ---: | ---: |
| 10 / 10 | 357.79 − j932.74 | < 0.000001 | 180.23 − j1372.78 |
| 9 / 11 | 496.14 − j1065.34 | −23.07 + j412.59 | 180.60 − j1454.84 |
| 11 / 9 | 496.14 − j1065.34 | 23.07 − j412.59 | 180.60 − j1454.84 |

Exchanging the unequal arms reverses C and preserves D. A
[point sample can give spurious imbalance](../physics/doublet/README.md#a-false-common-signal-from-point-samples).
The calculations integrate the current around each ring.

### The original search

Use equal arms and add an open, isolated, 20 mm diameter support from
$z=2$ to 14 m, parallel to the positive-$y$ leg. Its axis is at
$y=36$ mm plus the surface gap $h$. The support has no drive or load.
Let $Z_0$ be the unsupported antenna and $R=|Z(h)-Z_0|/|Z_0|$.
Use each material's own baseline and hold the physical drive fixed.

No interval among the 25 logarithmically spaced samples from 2 m to
50 mm bracketed a 5% change. The largest sampled changes were 0.0732%
for [perfect conductors](predictions/site-pec-survey.csv) and 0.0751%
for [copper](predictions/site-copper-survey.csv). We kept the original
decision and checked 50 and 52.5 mm with finer meshes. At 50 mm
the results were

| Calculation | ΔZ, Ω | R | $dR/dh$, per m |
| --- | ---: | ---: | ---: |
| Antsolve, perfect | 0.05617 + j0.75229 | 0.07551% | −0.03924 |
| Separate support basis, perfect | 0.05614 + j0.75271 | 0.07556% | −0.03930 |
| Antsolve, copper | 0.04616 + j0.76023 | 0.07747% | −0.04025 |

With the original angular change from 1 to 2 on the support, ΔZ moved
by 3.14% and its slope by 4.73%. The weak current C also needed a finer
axial check on the line. The [endpoint comparison](check_site.py) uses
one more angular order on the support and 294 instead of 196 panels
for the wire check. The [first independent mesh](wirecheck/support-first.csv)
left four quantities unresolved. The [next one](wirecheck/support.csv)
uses an independently integrated coupling and a global axial expansion
on the support. The two approaches share the doublet basis and earlier
self-interaction method. This comparison targets the **change** on
adding the support.

We recorded the perfect-metal prediction at `5001f0b` before exchange.
The complex discrepancies at 50 mm were 0.055% for ΔZ, 0.141% for its
slope and 0.018% for the change in the oblique radiation field at 1 W
accepted. Converting the sum of absolute final changes in R to distance
with the local slope gives 0.032 mm for Antsolve and 0.017 mm for the
independent calculation. These are numerical variations at the endpoint.

### What a local field probe sees

Away from the drive, the tangential electric field must vanish at the
surface of a perfect conductor. At 13.875 m on the positive leg, the
hoop component instead rose from 31.76 to 58.35 mV/m when the axial
panels shortened from 630 to 420 mm. The finer mesh put that probe
only 5 mm from a panel boundary.

The [local field study](route/local/README.md) integrates the residual
over fixed physical spans on both legs. On all four spans the combined
tangential RMS **fell by about a third**. Most of the hoop error tracks
the distance from a panel midpoint. A much narrower axial peak appears
close to boundaries. Increasing the sampling density moved the axial
RMS alone by up to 26%, leaving that component unresolved. These
measurements do not establish a pointwise bound on the field.

## Below 50 mm

We registered a [separate search](narrow.md) extending down to 3.125 mm.
At that gap the original [order 1 survey](predictions/site-pec-narrow.csv)
gives 4.23%. With [angular order 4](predictions/site-pec-narrow4.csv)
the change grows from 3.46% at 6.25 mm to 6.70% at 3.125 mm.
We confirmed the bracket at order 7 with 32 support panels.

[Safeguarded Newton steps](predictions/site-pec-search.csv) use the
PyTorch derivative with respect to a rigid support translation.
From 4.6875 mm the next gaps were 4.42563 and 4.43616 mm. We rounded
to **4.44 mm** and committed that one proposal at `dbdb99e`. Both
calculations then tested it and two positions 5% either side. The
[finer Antsolve calculation](predictions/crossing-fine.csv) uses angular
order 9 on the support, 40 support panels and 196 antenna panels.

![Three fixed predictions near the 5% crossing](../../docs/figures/clearance.svg)

| Gap between surfaces | Antsolve | Independent support |
| --- | ---: | ---: |
| 4.218 mm | 5.25647% | 5.25587% |
| 4.440 mm | 5.00146% | 5.00075% |
| 4.662 mm | 4.76470% | 4.76392% |

We recorded the three Antsolve points at `d522137` and all mesh checks
by `9a68c17`. The [reference values](wirecheck/narrow.csv) were
frozen at `02c9491`. The [separate calculation](wirecheck/few.md)
uses 96 global axial orders and angular order 16 on the support,
with 294 panels on the doublet. At the proposed gap both calculations
passed all nine comparisons on the first exchange. They differ by
0.0204% in the complex ΔZ, 0.0386% in its slope and 0.0469% in the
change in the oblique two-component field. The largest discrepancy
was 0.509% in C. The [replay](check_narrow.py) checks all three
points and the derivatives as well as the refinement criteria.

Using the local derivative to convert the summed absolute mesh changes
in R to a distance gives **0.00267 mm** for Antsolve and **0.00105 mm**
for the reference. These estimates cover the changes of discretization
tested here. They do not account for errors in the physical model.

At 4.44 mm, Antsolve predicts ΔZ = 2.78945 + j49.88696 Ω and a local
slope of −1.106 percentage points/mm. The induced imbalance C at the
1 V drive rises from 0.49 µA in magnitude at 50 mm to 14.73 µA.
The change in impedance is predominantly reactive.

### Pattern and loss

Normalize each complete field to 1 W accepted with positive real
scaling. Sample each of the $xy$, $xz$ and $yz$ cuts every 3°.
The table gives the largest absolute change in **linear** gain and
the largest magnitude of the complex vector change in $r e^{jkr}E$.
Their maxima can occur in different directions.

| Metal and gap | Bare peak gain on cuts | Max gain change | Max field change, V |
| --- | ---: | ---: | ---: |
| [Perfect, 50 mm](predictions/site-pec-fine-cuts.csv) | 1.6294 | 0.000594 | 0.00454 |
| [Perfect, 4.44 mm](predictions/crossing-pec-cuts.csv) | 1.6294 | 0.01620 | 0.12292 |
| [Copper, 50 mm](predictions/site-copper-fine-cuts.csv) | 1.5699 | 0.000538 | 0.00470 |
| [Copper, 4.44 mm](predictions/crossing-copper-cuts.csv) | 1.5699 | 0.01591 | 0.12412 |

At 4.44 mm the [copper estimate](predictions/crossing-copper-fine.csv)
gives 362.43 − j864.26 Ω, a change of 5.137% against its own baseline.
At 1 W accepted, 36.45 mW heats the doublet and line, 0.869 mW heats the
support, and 962.68 mW radiates. At 50 mm, the corresponding losses are
36.49 mW and 0.00951 mW. The heat belongs to individual conductors.
Radiation includes interference between them.

At constant voltage, the largest mesh change in support heating at
4.44 mm is 0.100% when going from 40 to 64 support panels. The change
in heating of the wire is below 0.003% across the same set of controls.

These numbers apply to one floating tube in free space. A grounded
mast, connections, loading and a real feed can change the response.
The sweep and the local calculation cannot establish a minimum
installation distance.

## Two blocks

At 299.792458 MHz a 500 mm dipole faces a square metal plate. The
[protocol](volume/protocol.md) fixes the original voltage span,
80 mm cubes, 20 mm gap between them and $e^{j\omega t}$ convention.
A is near the tip with $\epsilon_r=2-0.2j$. B is closer to the feed
with $\epsilon_r=3-0.1j$. Hold all metal and feed choices fixed in the
four configurations 0, A, B and AB.

| Change | [Surface currents](predictions/nominal-fine.csv), Ω | [Volume polarization](volume/nominal.csv), Ω |
| --- | ---: | ---: |
| B without A | 0.39135 + j1.12194 | 0.39119 + j1.11778 |
| B with A | 0.41754 + j1.03146 | 0.41745 + j1.02747 |
| Interaction | 0.02619 − j0.09048 | 0.02625 − j0.09031 |
| Restore direct paths | −0.00191 − j0.11379 | −0.00187 − j0.11369 |

The interaction is $Z_{AB}-Z_A-Z_B+Z_0$. Its complex discrepancy is
0.194%. For the last row we disabled **only** direct propagation between
A and B, leaving the metal free to respond to both. Feedback via the
metal still couples them. Both signals exceed five times their largest
individual mesh changes in each formulation.

At 1 V peak, Antsolve predicts 27.186 µW of heat in A and 1.964 µW in B,
with 1.86024 mW radiated out of 1.88939 mW accepted. All 15 nominal
comparisons pass. The largest discrepancy, 2.256%, is in the field
slope for moving B by itself. We also move both together, and vary
their real permittivities separately. The [volume reference](volume/README.md)
moves its grid with each cube and integrates the heat inside it.

### Offset block and circular dipole

Now replace the faceted dipole with a round one and move the center of B
from (−75, 25, 55) mm to (−65, −15, 55) mm. The tube, the plate and
both blocks all interact in this solve. The [independent calculation](volume/README.md)
uses different metal integration and a volume discretization inside
each cube. Both teams use the same ideal feed and free-space constants.

The [first prediction](predictions/reserved-fine.csv) at `13a56ce`
failed the mesh check for two quantities. Going from five to six
divisions per cube edge moved the B-only translation slopes of impedance
and field by 2.33% and 2.19% on the final reference scale. The limit was
1.5%. We repeated those checks at seven and eight divisions, including
separate metal and integration changes on the eight-division model.
We froze the [new prediction](predictions/reserved-solid8.csv) and its
controls by `ca07ad0` before seeing the [independent answer](volume/reserved.csv).
That file matches the [digest](volume/reserved.sha256) recorded at `abec8d3`.

| Difference from volume calculation | Six divisions | Eight divisions | Limit |
| --- | ---: | ---: | ---: |
| B-only translation slope of impedance | 3.760% | 1.738% | 3% |
| B-only translation slope of field | 3.697% | 1.825% | 3% |

**All 12 required comparisons pass at eight divisions.** The last
mesh changes of the two slopes are below 0.70%. The extra three
interaction comparisons remain diagnostics for this placement.

| Quantity | Antsolve | Volume |
| --- | ---: | ---: |
| Added impedance of both blocks | 2.02106 + j4.99593 Ω | 2.02030 + j4.98592 Ω |
| Heat in A | 27.011 µW | 26.972 µW |
| Heat in B | 2.474 µW | 2.468 µW |

The 6,541-unknown Antsolve calculation accepts 1.87238 mW and radiates
1.84289 mW. Transmission and reception agree within $4\times10^{-15}$
relative. The reciprocity test checks the same physical drive and two
receive polarizations used for the placement sensitivities.

### A local check can fail even when total power balances

Integrate the real inward Poynting flux on separate boxes of half-width
51 mm, enclosing just one cube each. Keep the solved currents fixed
while changing the integration order on the faces. In the fine nominal
model, the error relative to B's heat falls from 2.14% to 0.0231% to
0.00184% at orders 10, 16 and 24. With the offset B and the original
six divisions, the errors are **60.7%, 2.19%, 0.00278% and 0.000186%**
at orders 10, 16, 24 and 32. One face is close to the dipole. Increasing
the accuracy of the exterior integral resolves the discrepancy without
changing the antenna. This diagnostic is independent of the global
energy balance, which is already close to machine precision.

[The checks](check_blocks.py) also make each body transparent and
compare with its removal. A discretized interface can still scatter
when it should be invisible. We retain this residual in ohms.
The largest is 0.01295 Ω for B in the offset six-division model.

After exchanging predictions, we [reversed the order](predictions/reserved-reversed.csv)
of the two blocks and materials at eight divisions. Impedance, both
polarizations, radiation, work and individual heats changed by less
than $9\times10^{-14}$ relative. The order 32 fluxes agree with each
block's heat to within 0.00014%. Increasing the integration order
from 24 to 32 changed them by less than 0.001%.

## Study guide

| Question | Evidence |
| --- | --- |
| Does current flow continuously through a bend? | [Round sections and current through a ring](round/README.md), [elbow and route fields](route/README.md) |
| How are touching and separated elements integrated? | [Singularities on a curved surface](singular/README.md), [mutual fields and translations](mutual/README.md) |
| Can several feeds share the same metal? | [Multiport power and reciprocity](ports/README.md) |
| How does copper change the answer? | [Internal diffusion and the limits of a local loss model](loss/README.md) |
| Which fields and powers belong to each object? | [Electric and magnetic interactions](solids/README.md), [energy by body and external illumination](energy/README.md) |
| What is independent of the installed implementation? | [Conductor calculations](wirecheck/README.md) and [volume calculations](volume/README.md) |

Four further investigations set limits on what we can infer from
these experiments. They are research calculations outside the public
assembly interface.

* [Ground](ground/README.md). For prescribed panel currents 3 mm
  above seawater, treating the weighted image with adaptive integration
  brought a height-slope error from 2.68% to 0.00106%. A driven
  antenna over soil still needs its own check.
* [Bonded metal](bond/README.md). Current through a tube bonded to a
  perforated roof needed local refinement even after global power
  balanced. A 53% shift in a much smaller [displacement current](bond/displacement.md)
  persisted on a finer roof. Refining the tube near the measurement
  plane reduced the changes in that complex quantity below 0.5%.
* [Physical feeds](feed/README.md). Changing the source radius moved
  the loaded-minus-bare admittance by 2.17%. Omitting the source's own
  work nearly erased the effect while leaving only a 39 ppm discrepancy
  in real power. A voltage on intact metal is a specific feed model.
* [Published metre-cube peak](peak/README.md). Reconstructing a published
  hybrid calculation at 265.67 MHz gave a discrepancy of 249 Ω. Resolving
  surface current across the wire and then refining in depth reduced
  it to 0.34 Ω. This explains the reconstruction. The original program
  and the separate pure moment-method mesh remain unavailable.

[Reproduction commands](reproduce.md) · [Live tests](../../tests/joint/) ·
[Earlier single-block study](../joint/README.md)
