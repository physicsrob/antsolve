# Could the edge of a ground plane shift the coated dipole result?

**A four-foot disk raised the modeled crossing by 2.96 MHz. Changing
the radius reversed the sign.** The shift matters for an impedance
comparison. It leaves most of the difference from the published curves
unexplained.

This is a [hypothetical fixture](protocol.md). We have no evidence
that this antenna was measured as a monopole on a disk. We tested the
finite-screen calculation separately against [four measured bare
monopoles](bare.md). That test uses a different laboratory and feed.

## A frequency-dependent change

Start with the [coaxial continuation](../coax/) and replace the
infinite conducting plane by a circular disk. Keep the aperture,
reference plane, antenna and upper mesh unchanged for each pair.
Compare using $x=2h/\lambda$ and $Y=Y_\mathrm{monopole}/2=G+iB$.
This gives the admittance convention of an image dipole. Only the
infinite plane gives exact image symmetry. The solver convention
for the frequency conversion is 299.8 Mm/s.

![Admittance changes for three radii as the coated antenna passes through resonance](edge.svg)

The dots represent [direct solutions](sweep.csv), with lines connecting
neighboring samples. At $x=0.42$ the disk of radius 609.6 mm adds
$0.496+i1.604$ mS. At 0.43 it adds $1.450+i0.310$ mS. At 0.46 the
change is $-0.247-i0.523$ mS.

| Ground | First descending B zero | MHz | Shift (MHz) | G at zero (mS) |
| --- | ---: | ---: | ---: | ---: |
| Infinite | 0.42252 | 623.38 | — | 17.01 |
| 457.2 mm radius | 0.41890 | 618.04 | −5.34 | 18.48 |
| 609.6 mm radius | 0.42453 | 626.34 | +2.96 | 17.80 |
| 762.0 mm radius | 0.42214 | 622.82 | −0.56 | 15.69 |
| 609.6 mm with exposed cable shield | 0.42453 | 626.35 | +2.97 | 17.87 |

An edge at radius $R$ gives a useful phase scale. A round trip to
the rim accumulates $-2kR$ radians. Across $x=0.36$ to $0.51$ this
predicts rotations of −243°, −324° and −405° in order of increasing
radius. Summing the principal phase changes of the simulated impedance
difference between adjacent samples gives −258°, −329° and −412°.
This calculation helps explain the ripple.
The Maxwell solve uses no assumed edge reflection coefficient.

## Comparison with the historical graphs

At the two [graph readings](../fixture/) of the descending B zero,
0.42975 and 0.43707, the four-foot disk gives −3.25 and −6.14 mS.
Its upper shoulder at 0.46 is $6.10-i6.65$ mS. The infinite plane
gives $6.35-i6.13$ mS there.

The following comparison uses each G or B marker at its own abscissa.
We retained markers whose full horizontal allowance lies within
the sweep, used the plotted vertical allowances and expanded the
interpolated ranges by 0.05 mS. The counts give overlap with
[those boxes](../delta/curves.py). RMS uses signed errors at the marker
centers, pooling both components with equal weight per marker.

| Model | Burke overlap | RMS (mS) | Jiao overlap | RMS (mS) |
| --- | ---: | ---: | ---: | ---: |
| Infinite plane | 2/16 | 2.30 | 3/14 | 3.43 |
| 457.2 mm radius | 3/16 | 3.23 | 2/14 | 4.08 |
| 609.6 mm radius | 7/16 | 2.01 | 1/14 | 3.40 |
| 762.0 mm radius | 2/16 | 2.41 | 1/14 | 3.22 |

These graphs trace back to the same experiment. Neither the reading
boxes nor this radius sweep describe a distribution of fixture errors.

## What the calculation includes

The PEC pin rises 101.6 mm above the disk. Pin and jacket radii are
0.315 and 1.850 mm. Lossless dielectric of relative permittivity 2.3
continues down the coaxial aperture. The [meridian solve](disk.py)
uses cubic finite elements for $Q=2\pi rH_\phi$. In ordinary space
the bilinear form is

$$
\int\left(\epsilon_r^{-1}\nabla Q\cdot\nabla v-k^2Qv\right)
\frac{dr\,dz}{r}.
$$

The axis imposes $Q=0$. The two disk faces have separate degrees of
freedom with a natural zero-normal-derivative PEC boundary. The top
aperture uses the [matched modal boundary](../coax/fixture.py).
At and beyond the rim, both meridians share their trace nodes.
Assembly there enforces continuity of the tangential fields. Stretched
coordinates absorb outgoing waves. The infinite control uses only the
upper block and closes the rest of its base with PEC.

The primary calculation isolates the edge with a solid back face
and no exposed line. For a return-current check, we also extended
a 2.5 mm outer-radius PEC coax shield from the disk through the lower
absorbing layer. At 0.42 the exterior current at the disk was 1.365%
of the TEM current in magnitude. The largest change in $Y$ across
the 16 frequencies was 0.0681 mS. The zero moved another 0.007 MHz.
This assumes a straight, axially symmetric, outgoing cable exterior.
A finite cable with a second reflection or a bent cable is outside
this calculation.

At 0.42 and 0.43, changing the 70 Ω aperture to 50 Ω or 97.4 Ω
moved the total $Y$ by up to 0.085 mS. The disk contribution
$Y_\mathrm{disk}-Y_\mathrm{image}$ changed by under 0.00072 mS.
All controls retain a zero-thickness disk, perfect metal and a
centered feed.

## Numerical checks and replay

* The three infinite-plane grids agree with the separately meshed
  coax problem within 0.000024 mS over the sweep.
* [Refining the mesh](controls.csv) changed total $Y$ by up to
  0.00033 mS and the disk contribution by 0.00012 mS. Increasing
  air clearance and absorber thickness together by 35%
  changed the disk contribution by less than 0.0000041 mS.
* Direct evaluations at the interpolated crossings and graph
  locations differ from local cubic impedance interpolation by
  at most 0.0025 mS. Each crossing residual divided by its local
  slope is below 0.00000036 in $x$.
* The largest discrepancy between accepted power from TEM reflection
  and integrated outgoing power was 0.093%. We used the real Poynting
  flux through the sides and ends of a cylinder in vacuum. With
  $e^{i\omega t}$ this is
  $-\eta\,\mathrm{Im}\int Q^*\partial_n Q\,ds/r\,/(4\pi k)$.
  On each contour we averaged the two one-sided derivatives at
  interior knots. The largest relative linear residual was
  $4.2\times10^{-8}$.

Run from the checkout. Replaying the two archived comparisons
requires only the standard library.

~~~sh
python -S -m experiments.lab.screen.assess
python -S -m experiments.lab.screen.holdout
~~~

For fresh disk solutions use NumPy, SciPy and PyTorch. The 147 coated
solves took about 142 CPU seconds with one thread and peaked near
640 MiB. The generated files go in a new directory.

~~~sh
out=.build/disk-study
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.lab.screen.study sweep "$out/sweep.csv"
python -m experiments.lab.screen.study controls "$out/controls.csv"
python -S -m experiments.lab.screen.assess --folder "$out"
~~~

The [plot script](plot.py) uses the committed sweep. See the
[separate measurement replay](bare.md) for the bare-monopole data.
