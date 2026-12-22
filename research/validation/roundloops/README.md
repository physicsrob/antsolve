# Two measured loops with circular wire

The two Ohio State experiments on pages 6 and 16 of the December 2026
antenna report used different antennas. With continuous round wire,
the modeled resonance of the **coated loop** falls just inside the
horizontal reading allowance. That conclusion changes with the
assumed bends and drive span. On the **loop around a dielectric block**,
the HiK resonance shift agrees to about 0.21 percentage points, while
the calculated conductance at the selected marker is 4.60 mS too high.

We chose the [nominal geometry and scoring rules](plan.md) before
the round-wire solves. The measurements and earlier calculations were
already known. The four additional jacket crossings follow up the
nominal result.

## What was measured

* [Stearns, QEX 2024, Table E and Figs. 6–7](https://www.fars.k6ya.org/docs/Stearns_K6OIK-Insulated_Wire_Models_Part_1_Lossless_Insulations-QEX-Nov_Dec_2024.pdf#page=9)
  shows five [selected OSU dots](../../../experiments/lab/independent/landmarks.csv)
  on two plots. Use the blue OSU symbols. The other curves are calculations.
  A covered copper center conductor from RG-59 forms the square. We use
  the 203.2 mm perimeter, 0.3175 mm metal radius, 1.8542 mm outside radius
  and dielectric constant 2.3. The feed location and the 2 mm span are
  assumptions inherited from the [wire comparison](../expanded/materials.md).
* [Tulyathan, 1976, Section III, Figs. 3-1 through 3-4](https://etd.ohiolink.edu/acprod/odb_etd/ws/send_file/send?accession=osu1751460070493946&disposition=inline#page=18)
  used a 3.02 × 1.51 inch half-loop on a four-foot square aluminum sheet.
  Wire diameter was 0.032 inch including tin. The inner and outer coax
  radii were 1/16 and 3/8 inch. We use the pin diameter for the drive
  width, 3.175 mm. The full loop after reflection has a 12.09 inch
  (307.086 mm) perimeter by the plot labels. The plots already give
  complete-loop admittance, so we apply no factor of two. For the two
  loads the reflected box is 2.36 × 1.02 × 2.60 inches along x, y, z
  respectively. Keep it centered on the wire square in the xz plane.
  Relative permittivity is 2.1 for PTFE or 10 for Eccoflo-HiK. This
  comparison uses the [same eight dots](../loop/markers.csv) and
  [four extra flank samples](../loop/flanks.csv) as the earlier strip
  calculation.

We compare against the indicated component of Y = G + jB at each
dot's own x = perimeter / free-space wavelength. The report uses the
near-zero B dot for the coated loop and HiK. For empty and PTFE it
interpolates two B dots. Our modeled zeros use direct solves within a
bracket, independent of the measurements. Interpolating the reactance
of Z = 1/Y gives a smooth secant estimate here. A final solve must give
|B| below 0.005 mS and an estimated remaining step below 0.00001 in x.
Reported shifts use 100 × (loaded x / empty x − 1).

## What the jacket changes

On the five published markers the mean absolute difference is **0.82 mS**
with the coating and **5.00 mS** on the same path with the plastic
removed. The [earlier wire comparison](../expanded/loops.csv) gives
1.35 mS for OpenNEC LD 7 at 24 intervals per undriven side. It used
sharp corners. The new comparison includes the effects of both the
current model and the assumed bends.

| Plot | x | MHz | Read, mS | Coated, mS | Bare, mS | Coated sample range, mS |
|---|---:|---:|---:|---:|---:|---:|
| G | 0.93060 | 1372.97 | 7.874 | 8.482 | 1.674 | 7.867 to 8.839 |
| B | 0.94951 | 1400.87 | 1.118 | 1.319 | 4.214 | 0.262 to 2.426 |
| B | 0.97117 | 1432.82 | 0.016 | −0.820 | 4.520 | −1.511 to 0.062 |
| B | 0.98771 | 1457.22 | −0.733 | −1.871 | 4.669 | −2.250 to −1.313 |
| B | 1.01678 | 1500.11 | −1.268 | −2.597 | 4.515 | −2.633 to −2.475 |

The estimated reading allowances are ±0.01011 in x and ±0.095 mS in G,
or ±0.00983 in x and ±0.158 mS in B. These come from symbol widths and
axis registration in the [source plot study](../../../experiments/lab/independent/README.md).
The final column takes the lowest and highest of three direct
solutions at the central x and both ends of its reading allowance.
The first three dots fall inside those ranges. Even allowing for
vertical reading error, the closest samples on the last two rows are
**0.42 and 1.05 mS more negative** than the measurements. The three
samples do not bound the curve between them.

The independent search gives **x = 0.96197 at 1419.26 MHz** with
G = 8.611 mS. The last B is +0.00015 mS and its slope from the nearest
trial gives an estimated remaining step of 0.0000015 in x. The measured
near-zero dot is higher by 0.00920 in x, or 13.57 MHz. This falls just
within one horizontal reading allowance. The same model without the
coating gives x = 1.09230 at 1611.53 MHz. That implies a **predicted
change of −11.93%**. The graph covers only the coated loop.

As a check, interpolate the two modeled samples at x = 0.94951 and
0.97117. Linear interpolation of B gives 0.96287 and interpolation of
reactance gives 0.96192. The latter comes closer to the independent
search in this case.

## What the block changes

The 6 × 3 × 6 box gives a 9.59% resonance decrease for HiK. The scan
gives 9.38%. At the measured G marker the round-wire solution is still
4.60 mS high. At the nearby B marker it is 7.45 mS high. The two markers
come from separate plots.

| Load | Observed x near B = 0 | Calculated x | Calculated MHz | Observed change | Calculated change |
|---|---:|---:|---:|---:|---:|
| Empty | 1.09176 | 1.10078 | 1074.63 | — | — |
| PTFE | 1.07513 | 1.07303 | 1047.55 | −1.52% | −2.52% |
| HiK | 0.98930 | 0.99520 | 971.56 | −9.38% | −9.59% |

Across the two shifts the mean absolute error is 0.60 percentage
points. The last B magnitudes were 0.0000064, 0.000036 and 0.000965 mS,
respectively. Replacing the final bracket's reactance slope with
the slope of B against x from the nearest direct trial gives estimated
remaining steps below 0.000001 in all three cases.

Keeping the metal fixed and refining the box to 8 × 4 × 8 moves the
PTFE zero to x = 1.07369 (1048.19 MHz) and the HiK zero to 0.99560
(971.95 MHz). Their shifts become −2.46% and −9.56%. The respective
changes of 0.060 and 0.036 percentage points are small compared with
the uncertainty in reading the shifts from the graphs.

The extra digits serve for replay. Moving each of the two x landmarks
by up to 0.012, independently, puts the PTFE change between −3.68% and
+0.68% and the HiK change between −11.46% and −7.27%. This illustrates
how much reading the scans matters. The measurement uncertainty is
unknown. The [previous strip results](../loop/README.md) were −2.46%
and −9.53%, with G = 28.86 mS at the HiK marker.

Across the eight original readings the mean absolute difference is
**1.92 mS**, compared with **4.07 mS** for the empty wire at all eight
frequencies. Both averages include the same three empty measurements.
At the HiK B dot the empty wire happens to lie closer to the reading,
despite missing the HiK resonance shift entirely.

| Load | Plot | x | MHz | Read, mS | Round wire, mS | Wire alone, mS |
|---|---|---:|---:|---:|---:|---:|
| Empty | G | 1.09898 | 1072.88 | 7.200 | 7.549 | 7.549 |
| Empty | B | 1.08577 | 1059.98 | 0.476 | 1.210 | 1.210 |
| Empty | B | 1.09487 | 1068.86 | −0.247 | 0.463 | 0.463 |
| PTFE | G | 1.06560 | 1040.29 | 8.868 | 9.671 | 7.189 |
| PTFE | B | 1.06894 | 1043.55 | 0.391 | 0.530 | 2.565 |
| PTFE | B | 1.08134 | 1055.66 | −0.392 | −0.997 | 1.578 |
| HiK | G | 0.99013 | 966.61 | 23.478 | 28.073 | 3.091 |
| HiK | B | 0.98930 | 965.80 | 0.001 | 7.452 | 4.567 |

The two HiK markers differ in x by only 0.00083, much less than one
dot radius. **If they describe the same frequency**, together they
imply a resistance near 42.6 Ω, or about 42.2–43.0 Ω with ±0.2 mS
vertical variation. The experimental plots provide no paired instrument
readings. The calculated resistance is 33.77 Ω at the B marker,
33.81 Ω at the G marker and 34.05 Ω at the calculated zero. On nine
samples from x = 0.9770 to 1.0022, spanning both horizontal reading
windows, the resistance ranges from 33.22 to 34.40 Ω. Moving within
these samples to reduce the B error leaves a substantial resistance
difference.

The four extra G samples follow the slopes on either side of the HiK
maximum. We keep them separate from the original eight readings.

| x | Read G, mS | Round wire G, mS | Difference, mS |
|---:|---:|---:|---:|
| 0.95304 | 9.786 | 6.235 | −3.551 |
| 0.96410 | 15.024 | 9.814 | −5.210 |
| 1.01855 | 11.071 | 13.594 | +2.523 |
| 1.02888 | 9.124 | 8.662 | −0.462 |

Both low-side samples are below the readings. The modeled G changes
by 3.58 mS over just 0.01106 in x between them, within the ±0.012
horizontal reading allowance for one point. The vertical allowances
are ±0.2 mS for HiK and ±0.08 mS for empty and PTFE.

## Geometry and limits

[The paths](model.py) include four tangent quarter circles with a
centerline bend radius twice the outside wire radius. A straight section
therefore has length L/4 − πR/2, where L is the centerline perimeter
and R is the bend radius. Opposing straight sections are separated by
L/4 + (2 − π/2)R. This convention keeps the stated perimeter and lets
the spacing increase slightly, to 52.39 mm on the covered loop and
77.12 mm on the larger one. The eight-inch bare control
keeps the coated centerline. The drive applies one peak volt over the
middle of the right leg, directed upward on continuous metal.

The primary models assume perfect metal and lossless dielectrics.
For the half-loop, image theory assumes an infinite perfect ground sheet.
This omits the actual sheet edges and coaxial aperture. Neither model
includes the cable, solder, an exposed jacket interruption or reflections
from the room. The separate 58 MS/m run uses homogeneous copper. Tin
thickness and RF losses are unknown.

The coating solver retains polarization on a conformal annulus. It
approximates the magnetic interaction and radiation of those currents.
For the five dots the electrical radius k₀b√εᵣ ranges from 0.081 to
0.088. These dimensions fall within the
[0.09 range tested against straight Maxwell solutions](../../../experiments/sleeve/periodic/README.md)
because b/a = 5.84 and εᵣ = 2.3. That straight-wire comparison gives
no error bound on a curved wire.

## Which assumptions matter

Change one input at a time at the coated loop's near-zero B marker
(x = 0.97117) and at the HiK G marker (x = 0.99013). These are checks
at fixed frequencies. The baseline has 62 panels, harmonics through
m = 1 and self and mutual quadrature orders 10 and 8. The first table
gives the magnitude of the change in complex admittance.

| Numerical check | Coated loop, mS | HiK, mS |
|---|---:|---:|
| Double all panel counts on the wire | 0.00287 | 0.00522 |
| Add angular harmonic m = 2 | 0.00068 | 0.00454 |
| Use quadrature orders 14 and 10 | <0.00001 | 0.00086 |
| Change only the box to 8 × 4 × 8 | — | 0.51032 |

The finer HiK box lowers G by 0.286 mS and raises B by 0.423 mS at
the G marker. Both changes exceed the 0.2 mS reading allowance. The
predicted G of 27.79 mS on that mesh still exceeds the reading by
4.31 mS. At the PTFE G marker, the same box change lowers G by 0.010
mS and raises B by 0.085 mS. These refinements show how much the result
moves locally. They give no general bound on discretization error.

The next table keeps B and G at the same two fixed frequencies.
The last column gives a separate search for the coated loop's zero.

| Physical assumption | Coated loop B, mS | HiK G, mS | Coated loop x near B = 0 |
|---|---:|---:|---:|
| Nominal | −0.820 | 28.073 | 0.96197 |
| Bend radius 1.5 times outside radius | −0.601 | 28.103 | 0.96464 |
| Bend radius 3 times outside radius | −1.121 | 27.944 | 0.95787 |
| Halve the drive span | −0.673 | 28.080 | 0.96348 |
| Double the drive span | −1.005 | 28.045 | 0.96012 |
| Copper at 58 MS/m | −0.835 | 27.858 | — |
| Graph reading | +0.016 | 23.478 | 0.97117 |

On the coated wire both the assumed bend and the drive width change
B much more than the tested wire refinements. None of the individual
changes closes the discrepancy at either marker. With copper the heat
accounts for 0.44% of accepted power on the coated wire and 1.46%
with HiK. The small numerical residual for the dielectric contributes
to that second number.

The horizontal reading allowance around the jacket's near-zero dot
runs from 0.96134 to 0.98100. With a bend radius three times the
outside radius or a 4 mm drive, the calculated crossing falls below
this range. With the nominal geometry, the tighter bend or the 1 mm
drive, it lies inside. The estimated remaining step in each of the
four additional searches is below 0.000003 in x. This variation
with geometry matters when interpreting agreement with a graph.

## Check the data

[solves.csv](solves.csv) preserves the normalized x of every direct
solve. The MHz column converts x to physical frequency with c =
299.792458 Mm/s. The solver_MHz column uses Antsolve's historical 299.8
Mm/s, preserving the same electrical perimeter as the wire controls.
Each row gives both computed components, the magnitude of current at
the joined ring, peak-phasor powers in mW and the linear system residual.
A nonzero seam current is possible because the two ends share a ring.
Radiation integrates the combined far field at orders 8 and 12, using
twice that many azimuths. Heat includes the signed residual of each
lossless block.

In the 108 direct solves saved here, the largest relative linear
residual is 4 × 10⁻¹³. Changing the sphere order from 8 to 12 changes
radiated power by less than 3 × 10⁻¹⁵ of accepted power. Radiation
plus heat agrees with accepted power to within 6 × 10⁻¹⁴, but the
apparent heat of a nominally lossless block reaches 19.3 parts per
million. That numerical residual matters when comparing the far-field
integral alone with input work.

Run from the checkout. The first command reads only the saved evidence
and original transcriptions. The second tests geometry and scoring.
The last commands recalculate the study in a temporary file and check
the new data. Use the project Python environment with NumPy, PyTorch
and a C++17 compiler for fresh solutions.

~~~sh
python -S -m research.validation.roundloops.report
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.roundloops.test_model
out=$(mktemp)
python -m research.validation.roundloops.run > "$out"
python -S -m research.validation.roundloops.report "$out"
~~~

For a smaller replay use a load, task and one or more variants. For
example, these commands print the five insulation markers, the HiK
crossing and a pair of feed-width checks.

~~~sh
python -m research.validation.roundloops.run jacket points main
python -m research.validation.roundloops.run high zero main
python -m research.validation.roundloops.run high probe short long
~~~
