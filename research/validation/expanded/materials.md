# Measurements with dielectrics

[Comparison guide](README.md) · [Antenna CSV](comparisons.csv) · [Scattering CSV](cube.csv)

## Wire insulation

The Fortran decks keep the measured metal. They have no insulation
input. For OpenNEC we used the same `GW` cards and added its native
[`LD 7`](https://github.com/maurymarkowitz/OpenNEC/blob/8ae388e305db7d1b1e2d0f4075e449e022793405/tests/ld7_insulated_test.deck)
on each covered tag. The two real inputs are relative permittivity
and **outer radius in metres**. OpenNEC [calculates distributed
inductance internally](https://github.com/maurymarkowitz/OpenNEC/blob/8ae388e305db7d1b1e2d0f4075e449e022793405/src/calculations.c#L482-L501).
We make no adjustment to either wire size. As a control the same card
with relative permittivity one reproduces the bare OpenNEC deck at
630 MHz. Antsolve uses [`solve_dipole` and `Jacket`](../../../docs/insulation.md)
to solve for the fields in an axisymmetric section. We take perfect
metal and lossless insulation throughout these wire tests.

### A full jacket

[Peters and Richmond, Figs. 8–9](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43)
give $L=203.2$ mm, metal radius 0.3175 mm, outer radius 1.8542 mm
and εᵣ = 2.3. The [original transcription](../../../experiments/lab/paper/README.md)
preserves both axes. We drive the middle 2 mm of a continuous conductor.
There is a single driven wire segment, and 24 or 50 equal segments
on each side. The finer grid brings neighboring segments from 4.19
to 2.01 mm, almost equal to the driven segment. No conductor or feed
dimensions change. The Antsolve points are the [existing direct
solutions](../../../experiments/lab/eight/README.md) at all 40 symbols.

| Model | Falling B zero (MHz) | Mean difference in G, 16 dots (mS) | Mean difference in B, 24 dots (mS) |
|---|---:|---:|---:|
| NEC-2, bare, 24 / 50 | 702.2 / 701.8 | 4.35 / 4.08 | 2.85 / 2.69 |
| NEC-2 EK, bare, 24 / 50 | 702.3 / 701.9 | 4.34 / 4.08 | 2.85 / 2.69 |
| OpenNEC with LD 7, 24 / 50 | 630.2 / 629.8 | 0.82 / 0.58 | 0.79 / 0.58 |
| Antsolve, axial | 623.5 | 0.65 | 0.78 |

The [illustration](../../../docs/figures/jacket-comparison.svg) uses a
separate [5 MHz grid](curve.csv). All scoring uses the frequency of the
individual G or B marker. We never combine two dots at different
frequencies into a measured impedance. The graph's near-zero B marker
at $L/λ=0.42909$ gives about 633 MHz. Its horizontal reading allowance
alone is about 9 MHz. The comparison is in electrical length. Converting
with the solver's 299.8 Mm/s instead of 299.792458 Mm/s moves that
marker by 0.016 MHz. An [interval check](../../../experiments/lab/eight/README.md)
finds 11 of 40 points outside Antsolve's combined reading and numerical
allowances. The central differences above are a different metric.

[Stearns, Figs. 4–7 and Tables D–E](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9)
plots the same experiment and a separate jacketed square loop with
203.2 mm perimeter and the same cross section. The black NEC-4.2 IS
dashes and green equivalent-wire curve overlap at this scale. The
[trace readings](../../../experiments/lab/independent/README.md)
put the dipole zero near 620 MHz, within about 7 MHz of reading precision.
We read the NEC-4.2 result from the published graph.

For the **jacketed loop** we assumed a 2 mm source centered on one side.
The other sides have 16 or 24 segments each. Divided by wavelength,
the measured perimeter near the B zero is 0.971 ± 0.010. The NEC-4.2
trace is around 0.980 ± 0.010. The [wire runs](loops.csv) give 1.111
with the jacket omitted and 0.957 with OpenNEC on either mesh.
The original comparison left Antsolve blank. The [closed-loop extension](../roundloops/README.md)
now supplies an Antsolve result for this round wire with its jacket.

### The general jacket model

Does the result for a straight rod carry over to the calculation used
for [bent feeders](../../../docs/insulated-doublet.md)? Repeat the same
dipole with `DefaultSolver.solve_surfaces` and its electrically thin jacket.
Keep the measured dimensions, 2 mm drive and εᵣ = 2.3. Use angular
order zero, which is enough by rotational symmetry. Each surface mesh
uses integration order 10. The [mesh definitions](../../../experiments/sleeve/axial/routed.py)
are shared with an earlier numerical experiment. We use the **inch**
dimensions from the original graph here.

This archived comparison imposed $k_0 b \sqrt{|\epsilon_r|} \leq 0.05$,
where $b$ is the outer radius of the jacket. For this wire the limit
was 848.4 MHz. The [runner](routed.py) preserves the original 29-point
selection. See the [higher-frequency tests](../../../experiments/sleeve/periodic/README.md)
for the other 11 points and the new limit for full bonded jackets.
On the same 11 G and 18 B markers, mean absolute differences from
measurement are 4.126 mS with NEC-2 bare, 0.710 mS with OpenNEC, 0.943 mS
with Antsolve axial and 0.943 mS with each Antsolve assembly mesh.

| Metal panels | Falling B zero (MHz) | Largest difference from the axial solver at those 29 points (mS) |
|---|---:|---:|
| [51, graded toward the ends](routed-standard.csv) | 623.536 | 0.00965 |
| [104, also graded toward the drive](routed-fine.csv) | 623.544 | 0.00087 |
| [184, same grading](routed-edge.csv) | 623.544 | 0.00092 |

The two formulations agree far more closely than either agrees with
the measured curve. This check covers a straight, continuous coating.
It cannot tell us how well a bend or a second conductor is modeled.

### A partial sleeve

[Popović, Djordjević and Kirćanski, Figs. 4a and 5](https://archive.org/download/radioelectronice00unse_6/radioelectronice00unse_6.pdf#page=46)
used a 126.2 mm rod of radius 3 mm, first bare and then covered on
its upper 100.1 mm by a sleeve of radius 5 mm and εᵣ = 2.1. We take the
[45 clear symbols](../../../experiments/lab/belgrade/readings.csv),
excluding the ambiguous overlapping symbols identified in the earlier
transcription. For a monopole over an ideal conducting plane, solve the
252.4 mm image dipole and double the resulting admittance. The common
drive spans 10.44 mm on the full dipole. Five equal segments cover
the exposed center. Each outer section has 10 or 15 segments.

| Result | Bare (MHz) | Sleeved (MHz) | Drop (MHz) |
|---|---:|---:|---:|
| Measured points | 546.80 | 528.35 | 18.45 |
| NEC-2 sampled, sleeve omitted | 544.01 | 543.92 | 0.09 |
| OpenNEC sampled | 544.01 | 532.56 | 11.46 |
| Antsolve sampled | 546.93 | 527.05 | 19.88 |
| NEC-2 on a common grid | 543.45 | 543.45 | 0 |
| OpenNEC on a common grid | 543.45 | 526.97 | 16.48 |
| Antsolve on a common grid | 546.92 | 519.29 | 27.62 |

Sampled values interpolate the first pair of B readings that go from
positive to negative. The bare pair is at 496.8 and 549.1 MHz, the
sleeved pair at 499.6 and 547.7 MHz. Sampling the same bare curve at
these different points produces the apparent 0.09 MHz shift. The
common-grid calculation bisects each curve on 445–600 MHz. Printed
digits make the arithmetic repeatable. The instruments cannot be
assigned that precision from this graph.

For the sleeved rod, OpenNEC and Antsolve give mean absolute conductance
errors of 1.00 and 0.57 mS. For susceptance the errors are 1.16 and
1.42 mS. With 10 outer wire segments the sampled OpenNEC shift is
11.52 MHz. The [previous coaxial aperture experiment](../../../experiments/lab/belgrade/README.md)
includes the 6.9 mm outer conductor radius. Its sampled 19.30 MHz
drop belongs to a separate research model. The table uses the
same idealized voltage span in each program.

The [earlier experiment discussed on pp. 143–144](https://archive.org/download/radioelectronice00unse_6/radioelectronice00unse_6.pdf#page=45)
varied rod length inside a long dielectric tube. We did not find a
specified tube length in that account. The coating inputs used here
end at or before the tip. A flush jacket would be a different test.

## Block inside a loop

This is a **second Ohio State loop**. The half-loop and its reflection
give a 12.09 inch perimeter. The block is centered inside it.
[Tulyathan, Figs. 3-2 through 3-4](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=20)
reports complete-loop admittance. See the [apparatus and scan
coordinates](../loop/README.md). Use a 3.175 mm drive and a round
wire of diameter 0.8128 mm in the three wire controls. The unloaded
wire zero is at perimeter/wavelength 1.106. These programs cannot
load that loop with a separate finite block.

Antsolve's [open sheet and solid model](../loop/model.py) uses a strip
1.6256 mm wide in place of the wire. Its response to the dielectric
is a calculation on that geometry. The column is a strip approximation
even where it agrees with the data. The [round conductor](../roundloops/README.md)
is a separate reconstruction.

| Change from empty | Measured | NEC-2 / OpenNEC, block omitted | Antsolve strip | Published calculation |
|---|---:|---:|---:|---:|
| PTFE, εᵣ = 2.1 | −1.52% | 0 | −2.46% | ≈−2.0% |
| Eccoflo-HiK, εᵣ = 10 | −9.38% | 0 | −9.53% | ≈−10.9% |

Use the final [medium empty and fine loaded zeros](../loop/solves.csv)
for the Antsolve shifts. For the G and B comparisons use the [direct
samples](../loop/samples.csv) on the first mesh. At the higher
permittivity the near-peak measured G sample was 23.48 mS. Both
unloaded wire models give 2.91 mS at that frequency. The strip with
the block gives 28.86 mS.

For the original author's calculation, follow the continuous B stroke
to the zero line. On the [calibrated scans](../loop/markers.csv) the
three pixels are approximately (1586,1444), (1400,1660), (1461,1480).
The last has a dot overlapping the stroke, so use the stroke 25 pixels
above and below it. [The reader](materials.py) gives 1.105, 1.082 and
0.984 respectively. A reading allowance of about ±0.012 in normalized
perimeter makes the small PTFE shift hard to distinguish. The original
author used a thin-wire calculation with dielectric polarization.
These are separate predictions, never additional measurements.

## A cube without a wire

[Eyraud et al., Table 1 and Figs. 6–8](https://www.fresnel.fr/perso/chaumet/articlepdf/Eyraud_RS_08.pdf#page=6)
measured scattering from a 79.90 mm polyethylene cube. This isolates
the dielectric response without a feed or a metal approximation.
The [81 readings](cube.csv) sample the published solid strokes every
10° from −130° through +130° at 2 GHz. The dashed calculation in the
paper is the authors' coupled dipole method (CDM). No restricted
experimental archive is required.

Antsolve's public assembly interface needs a metal port. Here we call its
[dielectric matrix](../../../antsolve/solvers/joint/solid.py) directly,
with the installed incident and far-field routines. The [calculation](polyethylene.py)
uses a unit plane wave, with zero phase at the cube center. For a
source angle $t$ from the vertical take arrival direction
$(-\sin t,0,\cos t)$ and polarization $(\cos t,0,\sin t)$. Rotate the
lab frame by the negative of the object angle. Project the far field
onto vertical or horizontal transverse polarization. With $F=r e^{jkr}E$
and unit incident field, bistatic cross section is $4π|F|^2$ in square
metres. Take ten times its base-10 logarithm for dBsm. No fitted scale,
angle or offset is applied.

Use the independent material measurement **2.30 ± 0.12**. The paper also
reports 2.35 selected by fitting scattering. We kept that as a separate
sensitivity case, along with 2.18 and 2.42. Each face has 8 × 8 cells
split into triangles. Repeating at 6 × 6 changes the comparable readings
by less than 0.05 dB. The [raw results](polyethylene.csv) include
the 4 × 4 mesh and complex amplitudes.

| Figure, incidence and object angle | Ordinary points | Mean / largest difference, Antsolve | Mean difference, published CDM |
|---|---:|---:|---:|
| 6, 90° and 0°, same polarization | 27 | 0.65 / 3.06 dB | 0.45 dB |
| 7, 30° and −45°, same polarization | 27 | 0.92 / 2.72 dB | 0.96 dB |
| 8, 30° and −45°, perpendicular | 25 | 1.80 / 6.07 dB | 1.97 dB |

**The two remaining cross-polarized points are the worst misses.**
At −10° the measurement is below −50 dBsm and Antsolve gives −33.7.
At 0° the measurement is −32.0 and the symmetric model has a null.
The [graph reader](scattering.py) preserves both off-scale values.
Bounding every off-scale value at −50 dBsm gives a **lower bound**
on the 27-point mean absolute difference, 2.94 dB for Antsolve and
3.15 dB for CDM. Do not interpret a numerical roundoff value at the
symmetry null as a measured depth. We compare magnitudes only.
The paper's complex-field metric also depends on phase.
