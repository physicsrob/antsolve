# Reading an air line inside a three-dimensional surface model

We replace the [voltage band at the bottom of the rod](../bond/README.md)
with a short section of coax inside the 100 mm box. All currents,
including those on the shield, belong to the same surface integral
equation. The rest of the conducting assembly can be asymmetric.
This [research code](launch.py) uses Antsolve's PEC triangle integrals
and the [existing mirror projection](../square/method.md#symmetry-and-the-matrix).
The centered mount retains eight images. The offset mount retains two.

## What is fixed

The rod rises 60 mm above the roof. Its 0.8 mm radius continues through
the aperture as the pin of an air line. The shield is a thin conducting
tube joined to the roof at a polygon of circumradius
$b=0.8\exp(2\pi\,50/376.73)$ mm. The circular limit gives 50 Ω.
A metal annulus shorts the pin to the shield 16 mm below the roof.
An impressed axial electric field drives current on the pin from
15.2 to 12.8 mm below the opening. Its line integral is 1 V peak.
A second drive from 15.2 to 14.4 mm runs separately on the same mesh.

The source is a computational means of launching a wave on a uniform
line. We report the ratio of current to voltage **at the roof**.
We retain the external surface of the short shield. The model omits a
long cable, dielectric supports, flange, solder and instrument.
The connector and the reference plane used in the experiment are
uncertain. The [source notes](sources.md) separate reported dimensions
from assumptions.

Use 16 flat faces around each conductor and 20 axial intervals inside
the line. The exposed rod has 24 axial intervals, graded at both ends.
A flat cap terminates the rod. Twelve concentric roof rings grade the
mesh away from the shield. Use a four by four grid on each box wall
and eight intervals per margin on the 780 mm ground sheet. As in the
[earlier analysis](../bond/README.md), the bottom of the box opens
through the sheet. All surfaces are thin perfect conductors.

## The TEM voltage at the opening

A polygonal coax has a different characteristic impedance from a circular
line. Solve the [two-dimensional electrostatic problem](profile.py)
with potential $u=1$ on the pin and $u=0$ on the shield. Mirror the
half-facet wedge with Neumann sides. Using the capacitance per metre
$C=\epsilon_0\int|\nabla u|^2 dA$, the TEM impedance in air is

$$
Z_c=\frac{1}{c C}=\frac{\eta}{\int|\nabla u|^2 dA}.
$$

Piecewise linear triangular elements on 128 radial and 64 transverse
intervals per wedge give 49.9279 Ω. Doubling both counts changes this
by 0.0007 Ω. Nothing from the measured antenna sets this value.

Let $s$ increase down the cable. Integrate current **upward** around
the pin at 11 rings from 2.4 to 10.4 mm in 0.8 mm steps. In the
$e^{j\omega t}$ convention the upward voltage wave varies as
$e^{jks}$. The current in a uniform TEM line then obeys

$$
I(s)=I_0\cos(ks)+j(V_0/Z_c)\sin(ks).
$$

Use Antsolve's [wave speed and impedance](../../../antsolve/solvers/_conventions.py),
299.8 Mm/s and 376.73 Ω. We set $k=2\pi f/c$.

Read both complex coefficients by linear least squares and report
$1000 I_0/V_0$ in mS. Repeat with only the inner seven cuts.
This fit separates the two waves in the computed field. There is
no fit to any instrument reading and no adjustable phase delay.
Evanescent fields, residual line dispersion and radiation from the
outside of the shield can affect this extraction.

## Internal checks

For each of the two field solutions compare the work at the source
to two quantities.

1. The TEM power at the mouth is $\Re(V_0 I_0^*)/2$.
2. Integrate the outgoing field over the full sphere. Use the signed
   edge currents on every triangle, four by four Gauss points on each
   triangle, 36 Gauss points in polar cosine and 64 uniform azimuths.
   Evaluate only a symmetry sector of directions after summing all
   physical source images.

The [replay](check.py) requires relative discrepancies below 0.002
for the extracted line power and $10^{-5}$ for radiation. Check both
directions of transfer between the two source bands to $10^{-10}$ S.
The sources couple almost entirely to the same TEM wave. The orthogonal
combination is nearly dark, so we admit roundoff of $10^{-11}$ S in the
smallest eigenvalue of the Hermitian conductance matrix. The
two source powers must each be positive. Require relative equation
residuals below $10^{-9}$ and line fit residuals below $10^{-4}$.
Neither the drive change nor the shorter sampling window may move
admittance by 0.01 mS. These are numerical consistency tests.

## Controls at 1,140 MHz

In [controls.py](controls.py), remove the line and fill the aperture
with conductor, retaining the same triangles outside it. Drive four
axial bands, 1.875, 3.75, 7.5 and 15 mm wide, on that one mesh.
The numerical suffixes on the G and B columns of [band.csv](band.csv)
give the widths in units of 1.875 mm.
Integrate each linear current basis exactly over the part inside the
band. At 15 mm the drive ends on a ring, allowing a direct comparison
to the public voltage testing rule. Run both the capped and open tube.

Change one physical assumption at a time on the coaxial model.

* Halve the pin and shield radii and let the pin protrude 1.6 mm
  above the roof before stepping to the rod radius. The tip stays
  at 60 mm. The step and narrower line together form this control.
* Keep the full pin radius and lengthen the rod by one diameter.
* Keep the rod fixed and use a 1,050 mm square sheet. Use 11 margin
  intervals to maintain approximately the original pitch.

For a combined mesh check hold the input dimensions fixed and repeat
with 36 axial intervals on the rod, 40 along the line, 16 roof rings,
six by six walls and ten margin intervals. Keep 16 facets around each
conductor for this comparison.

On a separate circular disk of radius 50 mm, compare the [axial
aperture](../../../docs/coaxial-feed.md) against the explicit 3D line
on an equal-area polygon. Use 12 intervals per original edge on the
outer square before mapping its vertices radially to the disk.
Refine to 18 intervals, 24 facets, 48 rod intervals, 40 line
intervals and 16 rings. The circular solver uses an unbroken PEC
underside and a modal boundary at the mouth. This control checks the
method and the plane convention across different idealizations.

| 50 mm radius disk, 1,140 MHz | Input admittance at the mouth, mS |
|---|---:|
| [3D line](controls.csv), 16 facets | 26.687 + j27.927 |
| 3D line, finer mesh with 24 facets | 26.928 + j27.880 |
| [Axial aperture](axis.csv), level 1 | 27.133 + j28.087 |
| Axial aperture, level 2 | 27.134 + j28.087 |

Relative to the finer axial result, the complex difference falls from
0.474 to 0.292 mS. The change between axial results is 0.00094 mS.
The residual between the two methods includes the treatment of the
shield exterior. Power agreement alone cannot establish mesh accuracy.

## The two York stations

For the [paired screen models](york.py) carry over Mann's
[rod and mesh](../square/method.md). Set the line wall radius to
$3.175\exp(50/60)$ mm as in the earlier [disk calculations](../coaxial/README.md).
Scale the cable length and all drive and sampling depths by 3.175/0.8.
Use a 63.5 mm line. Regrade the same number of concentric sheet rings
with one at the shield radius. Keep the same rod cuts. The external
triangles of the matched band and open-tip coax model must coincide.
The disk uses the original equal-area map of the outer square grid.
Keep the authors' doubled impedance convention throughout the York
table. It has no role in the box admittances.

For the [exposed pin tests](protocol.md#follow-up-at-74-mm) keep
the same 58 by 58 outer grid, 16 facets, 63.5 mm cable and readout
planes. Quarter the two coax radii. Add 16 radial intervals to the
sheet inside the old opening. The 40 cable intervals are 1.5875 mm
long. Use four or eight 0.79375 mm intervals along the exposed pin
and six from the pin to the tube on its flat shoulder. Compress the
first eight rod intervals between the shoulder and 9.867 mm above
the sheet. Keep the remaining 28 intervals and tip position.
The `span_mm` column records the original band width used to
construct this mesh. The axial field driving the pin stays inside
the shield.

For the taller shoulder, [repeat with local refinement](refined.csv).
Subdivide the line, short, exposed pin, shoulder, base of the tube
and new portion of the sheet as specified in the
[protocol](protocol.md#local-numerical-check). The tip position and
sheet outline remain unchanged.

For a 50 Ω line the measured resistance at a zero of reactance
gives an independent check on whether a delay could explain the
discrepancy at that frequency. For **doubled** impedance $Z$, use
$\rho=|(Z-100)/(Z+100)|$. The two possible real-axis values at
any phase are $100(1-\rho)/(1+\rho)$ and its reciprocal times
10,000. We never shift a reading to select one of these values.

## Reproduce

From a checkout, replay the CSVs and the [transcription
comparison](sources.md) with the standard library.

~~~sh
m=research.validation.feedstudy
python -S -m "$m.check"
python -S -m unittest "$m.test_check"
~~~

For new calculations use NumPy, SciPy, PyTorch and C++17. Output files
are created exclusively. Each completed station is flushed to disk.
The four line and band studies reuse the mirror sectors and the same
triangle kernels as Antsolve. The two axial solves use the installed
Python interface and an independent field equation. Given a fresh output
directory, the last command verifies that the computed terminal components
match the saved results to 0.0001 mS or 0.0001 Ω as applicable. This is a
repeatability threshold.

~~~sh
m=research.validation.feedstudy
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest "$m.test_launch"
python -m "$m.sweep" "$out/sweep.csv"
python -m "$m.controls" axis "$out/axis.csv"
python -m "$m.controls" band "$out/band.csv"
python -m "$m.controls" controls "$out/controls.csv"
python -m "$m.york" "$out/york.csv"
python -m "$m.york" --pins "$out/pins.csv"
python -m "$m.york" --refined "$out/refined.csv"
python -S -m "$m.check" "$out"
~~~

The 43 saved calculations took 50 min 05 s elapsed, including thermal
pauses, and 20 min 39 s of CPU time with other studies running. We used
one thread and excluded time in the job queue.
