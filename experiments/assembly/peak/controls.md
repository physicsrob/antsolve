# Which choices move the peak?

[Conclusion](README.md) · [Protocol after the first point](protocol.md) · [Equations](method.md)

## What the figure resolves

Apply the [existing calibration](../../physics/figure6/digitize.py) to
the filled hybrid symbols in
[Ilić et al., Fig. 6](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf#page=6).
There are 50 interior frequencies on the inferred grid $10+n(590/60)$
MHz for $10\le n\le59$. The [reader](symbols.py) recovers 50 resistance
and 49 reactance ordinates, missing reactance at index 36. The largest
change in [centre coordinates](symbols.csv) under three thresholds
is 0.55 pixel or less. The largest horizontal deviation from the grid
is 0.45 MHz.

Keep the [primary calculation](sweep.csv) fixed. The first allowance
below uses ±9 Ω vertically. The wider one adds the larger adjacent
absolute secant slope times 0.6 MHz where the reader finds both
neighbours, as in the [previous estimate](../../physics/figure6/README.md).
These are graphical estimates with correlated errors.

| Component | Median absolute miss (Ω) | Largest (Ω) | Within 9 Ω | Within wider estimate |
| --- | ---: | ---: | ---: | ---: |
| Resistance | 4.13 | 23.28 | 39/50 | 50/50 |
| Reactance | 2.86 | 15.40 | 47/49 | 49/49 |

All eleven fixed-grid resistance misses are low. Both reactance
misses are high. A further check linearly interpolates the plotted
symbols to ask whether one horizontal displacement can satisfy both
components within 9 Ω. Each of the 49 pairs admits some displacement
within ±0.6 MHz. No common shift works across frequencies. Index 25
needs −0.36 to −0.13 MHz and index 28 needs +0.09 to +0.44 MHz.

Combine the wider intervals with the [bare trace](../../physics/figure6/plot.csv)
and take the [admittance extrema](../../physics/figure6/compare.py) at
the corners of each impedance rectangle. The volume conductance change
lies outside all three intervals. The corresponding susceptance changes
fall inside.

| MHz | Graph ΔG (µS) | Graph ΔB (µS) | Volume ΔG + jΔB (µS) |
| ---: | ---: | ---: | ---: |
| 255.83 | −44.08 to 23.95 | 113.32 to 191.40 | 32.19 + j162.98 |
| 265.67 | −34.81 to 13.92 | 114.34 to 174.94 | 28.22 + j160.23 |
| 275.50 | −41.07 to 11.40 | 108.46 to 171.19 | 22.97 + j166.66 |

## The wire and source

Use the same coarse model at 265.67 MHz. Each control changes one
choice from the baseline except the third row, which extends the second.

| Assumption | Bare Z (Ω) | Loaded Z (Ω) | ΔY (µS) |
| --- | ---: | ---: | ---: |
| Ring, point source | 2424 + j317 | 2411 − j464 | −5.55 + j130.02 |
| Reduced wire kernel | 2426 + j312 | 2409 − j469 | −5.55 + j130.04 |
| Also couple on axis | 2426 + j312 | 2409 − j469 | −5.55 + j130.04 |
| 10 mm voltage span | 2251 + j695 | 2499 − j21 | −5.54 + j128.65 |
| 10 mm metal clearance | 2424 + j317 | 2410 − j438 | −3.92 + j126.00 |

The ring and reduced models each fall inside all eleven visible bare
trace ranges across six frequencies. The span model fits five. Spreading
the drive over 10 mm of continuous metal moves loaded impedance by
451 Ω here, yet changes ΔY by just 1.36 µS. A [different physical
feed](../../physics/feed/README.md) can alter the current itself.

## What the transparent current reveals

The nearest face has $n=-\hat x$ and $J_z=-H_y$. Evaluate the bare
ring field at $x=10$ mm, $z=250$ mm and divide by the local wire
current. At fixed $z$ the axial component of an order-four surface
current lies in the cubic space along $y$. [Project](trace.py) the
complex profile onto independent Legendre polynomials on each panel.
Each orthogonal projection minimizes integrated squared error.
Restriction to any smaller space would only increase that minimum.

For one 500 mm interval the minimum relative norm error is 65.7%.
Two equal intervals give 45.2%, and a first cut at 158.57 mm gives
29.7%. Four graded intervals starting with 35.52 mm give 4.1%.
A single degree-15 polynomial gives 4.8%. Changing the quadrature
order from 14 to 22 moves these numbers by less than
$2\times10^{-12}$ in absolute fraction. See [all profiles](trace.csv).

## Power, transparency and phase

At 265.67 MHz on the coarse grid, replacing the dielectric by air
gives a spurious $-32.97+j22.69$ µS. For the dielectric itself the
difference from the [volume solution](../../physics/ilic/loaded.csv)
is $-33.77-j30.22$ µS. The two conductance errors agree closely.
Their susceptance errors have opposite signs. Subtracting the air
residual would leave a 53 µS error in susceptance.

This sign change is possible even for a common matrix perturbation.
For unit drive $v$, symmetric effective wire matrix $Z$, and current
$i=Z^{-1}v$, differentiation gives
$\delta(v^T Z^{-1} v)=-i^T\delta Z i$. The current enters twice,
without conjugation, and its phase depends on the loading.

The [independent radiation integral](../../physics/peak/radiation.py)
uses 24 polar nodes and 48 azimuths including interference between
the wire and both equivalent currents. On the original ring-wire
sweep its worst relative imbalance is below $9\times10^{-11}$.
Power closure tests consistency. A transparent interface tests whether
the geometry introduces a spurious response.

## Which cells matter?

At 265.67 MHz [tighter quadrature](../../physics/peak/method.md#integrating-without-singular-samples)
changes the baseline loaded impedance by less than 0.000001 Ω.
The [axis controls](controls.csv) below double the number of uniform
cells in one direction, cutting each existing interval in two.
The first three rows all use the same current space.

| Change | Surface coefficients | Loaded ΔY (µS) | Air ΔY (µS) |
| --- | ---: | ---: | ---: |
| Original, interior order 5 | 384 | −5.55 + j130.02 | −32.97 + j22.69 |
| Interior order 4 | 384 | 9.74 + j126.74 | −20.78 + j21.89 |
| Interior order 6 | 384 | −5.77 + j128.95 | −33.21 + j21.66 |
| Depth $x$ | 640 | −5.34 + j127.81 | −33.01 + j20.81 |
| Along wire $z$ | 640 | −5.22 + j122.02 | −32.56 + j11.77 |
| Across wire $y$ | 640 | 17.57 + j151.18 | −10.74 + j14.50 |
| Across wire, cut at 158.57 mm | 640 | 27.64 + j162.44 | −0.84 + j13.96 |

The largest improvement comes from resolving the transverse field,
and placement matters at fixed cost. The change with increasing
interior order is nonmonotone. Also, replacing the interior by a
[boundary integral equation](../../physics/peak/README.md) on the
original coarse surface moves ΔY to $7.13+j135.58$ µS, with an
air residual of $-21.21+j17.40$ µS.

To locate the dominant error, introduce the cut at 158.57 mm
[separately in the surface and interior spaces](method.md#changing-the-two-grids-separately).
The table gives the magnitude of the difference in loaded impedance
from the [volume solution](../../physics/ilic/loaded.csv).

| MHz | Original (Ω) | Field cut only (Ω) | Current cut only (Ω) | Both (Ω) |
| ---: | ---: | ---: | ---: | ---: |
| 255.83 | 207.1 | 208.0 | 39.6 | 10.6 |
| 265.67 | 249.0 | 250.0 | 39.1 | 11.4 |
| 275.50 | 238.1 | 238.9 | 31.2 | 9.4 |

The [field-only change](separate.csv) has little effect on the coarse
surface. With the surface cut, refining the field too is valuable.
For example, at 265.67 MHz the current cut alone overshoots to
$36.15+j160.70$ µS, and both cuts give $27.64+j162.44$ µS.

## The remaining depth error

Now use [graded grids](../../physics/peak/method.md#one-quadrant-of-a-cube)
with order-three currents and order-four fields. Counts refer to cells
on the quarter domain, along $x,y,z$. At 265.67 MHz the 3 × 4 × 3
hybrid gives $2164.53-j535.86$ Ω. Increasing only the two tangential
counts to 3 × 5 × 4 changes Z by a mere 0.35 Ω. Both answers miss the
volume result by over 8 Ω.

On the original 3 × 4 × 3 surface, increase just the field resolution
in depth to 5 × 4 × 3. The miss drops to 0.36 Ω. The following table
compares distances to the volume calculation on all three samples.
The [first two hybrid grids](refine.csv) have matching field and
current cells. The [depth tests](depth.csv) include both differing
and matching grids. The first field-only depth run at 265.67 MHz
is in [the earlier controls](separate.csv).

| MHz | 3 × 4 × 3 (Ω) | 3 × 5 × 4 (Ω) | Deeper field only (Ω) | Both 5 × 4 × 3 (Ω) |
| ---: | ---: | ---: | ---: | ---: |
| 255.83 | 8.08 | 7.93 | 1.16 | 0.62 |
| 265.67 | 8.32 | 8.25 | 0.36 | 0.34 |
| 275.50 | 7.27 | 7.29 | 0.73 | 1.14 |

For the main comparison use the matching 5 × 4 × 3 hybrid, 3 × 5 × 4
boundary integral and level-10 volume results. The largest pairwise
differences are 0.97, 1.17 and 1.40 Ω respectively at the three
frequencies. The final hybrid's air residuals have magnitudes 0.70,
0.75 and 0.81 µS, slightly larger than with the deeper field alone.
The boundary integral residuals are all below 0.04 µS. Numerical
agreement at these three frequencies supplies evidence of convergence
under shared metal assumptions. It cannot provide a rigorous error
bound.

## Reproduction

Run from the repository root. The first command reads the checked-in
tables with the Python standard library. The remaining numerical
commands need NumPy and SciPy. Keep one thread per run.

~~~sh
python -S -m experiments.assembly.peak.compare
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.assembly.peak.test_peak
out=$(mktemp -d)
for group in sweep controls refine separate depth
do
  python -m experiments.assembly.peak.study "$group" > "$out/$group.csv"
done
python -m experiments.assembly.peak.trace --plot "$out/profile.svg" > "$out/trace.csv"
python -S -m experiments.assembly.peak.compare "$out"
~~~

The replay uses [saved markers](symbols.csv) unless the output directory
contains a new symbols.csv. To re-read the [original PDF](https://www.engr.colostate.edu/~notaros/Papers/2009_Higher%20order%20hybrid%20FEM-MoM.pdf)
add Pillow and Poppler's pdfimages, then run the following in the same shell.

~~~sh
python -m experiments.assembly.peak.symbols /path/to/article.pdf > "$out/symbols.csv"
python -S -m experiments.assembly.peak.compare "$out"
~~~

All tabulated impedances are in ohms and admittance differences in µS.
Field and surface counts use the quarter problem. The imbalance column
is the fractional difference of coherent radiation from accepted power
for drives with a matching radiation model. Blank entries are unchecked.
The reciprocity column is the relative Frobenius norm of the reaction
matrix minus its transpose.
