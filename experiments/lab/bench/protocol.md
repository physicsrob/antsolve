# The impedance at the top of a two-wire line

Keigo Iizuka and Ronold W. P. King measured a brass dipole and its
parallel feed line in the same apparatus. Their
[1962 paper, pp. 776–777](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=2)
reports the apparent terminal admittance of the system. It also
discusses how to correct that reading to estimate an ideal dipole
driven at the center. **Use the uncorrected experimental traces in
figure 1**, case II in table 1. Model the feed explicitly. Do not
use theoretical traces, the zero-spacing extrapolation, or the
authors' reactive correction network as targets.

## Prior information

The choice was made from the apparatus description, dimensions, table 1,
text identifying figure 1, axis range and legend labels. The text
indicates that theory and experiment differ in amplitude and position.
The antenna is expected to have its first resonance near quarter-wave
arms. No numerical antenna readings, resonance positions or plots have
been inspected. Freeze this protocol and the model before solving,
then freeze all predictions and variations before reading the curves.
The experiment is historical and public, so this procedure can prevent
fitting to the plotted outcome but cannot reproduce a blinded laboratory.

## Apparatus and idealizations

* Use the reported frequency 833.33 MHz and reported wavelength 360 mm.
  Convert electrical half-length $x=\beta h$ to physical tip reach
  $h=360x/(2\pi)$ mm. Predict at **1.0, 1.5, 2.0, 2.5 and 3.0 rad**.
  These fixed half-radian stations bracket the first resonance and
  extend to nearly half-wave arms.
* The line and antenna have the reported common radius $a=3.18$ mm.
  The line centers are $b=12.70$ mm apart. Use the reported line
  admittance $Y_c=6.33$ mS. The small difference between the two
  reported frequency and wavelength conventions is retained. Propagate
  waves in the numerical fit at the solver's actual wavenumber.
* Model open circular tubes, perfectly conducting in free space.
  Ignore the polyfoam spacers. The feed line is centered on the plane
  $x_{\rm Cartesian}=0$. The arms run along the Cartesian x direction
  at height $z=0$ with tips at $\pm h$. The line runs below them.
  The measurement plane is taken through the arm axes.
* The per-arm straight length is $h-b/2-R$. Model each transition as
  a tangent quarter turn of centerline radius $R=1.5a$. This puts the
  vertical tangency at $z=-R$ and preserves the tip reach $h$. The
  distance along the arm and bend to that point is
  $h-b/2-R+\pi R/2$. The paper does not specify that bend profile.
* Place the drive 450 mm below the reference plane. Two lower quarter
  turns of radius 4.60 mm join the vertical legs to a horizontal bridge
  of length $b-9.20=3.50$ mm. Each straight vertical length is
  $450-R-4.60$ mm. Apply a uniform 1 V peak rise over the bridge.
  This truncates the unknown launch end of the line far from the
  measurement plane.

## Estimate a terminal response

Let $s=-z$ increase down the line, and take positive current toward
the antenna on the right and away from it on the left. Use the mean of
these two oriented ring currents at 61 equally spaced positions between
90 and 360 mm from the plane. Fit two waves by ordinary complex least
squares under the positive-time convention

$$I(s)=A e^{+jks}+B e^{-jks}.$$

The reflected voltage has opposite sign to the reflected current.
Report $\Gamma=-B/A$ and $Y=Y_c(1-\Gamma)/(1+\Gamma)$ at the
top of the line. The impedance at the driven bridge is a separate
diagnostic. Fit two overlapping windows of the same samples, 90–270 mm
and 180–360 mm, to check the dependence on position.

## Controls and comparison

* Use angular harmonics through 3, integration order 10 and the fine
  axial cuts in [the model](model.py). Change axial cuts, angular
  cutoff (2) and integration order (8) one at a time. Seek movement
  below 0.01 in complex reflection for each variation, normalized
  equation residual below $10^{-8}$, power imbalance under 0.1% and
  relative current fit residual under 2%. Report failures. If a
  numerical change is too large, retain it and test one further
  refinement in that dimension before reading the observations.
* Vary line length to 540 mm, excite just the middle half of the
  bridge, try upper turn radii $1.1a$ and $2.5a$, and test a finite
  conductivity of 15 MS/m separately. This last value is an assumed
  scale for a loss check. The actual alloy and tubing thickness are
  unknown. Move the reporting plane by $\pm a$ along the line via
  the fitted phase. Keep the nominal answer fixed. Report sensitivity
  of $\Gamma$ to these choices and both fit windows, without turning
  these changes into measurement error bars.
* Extract conductance and susceptance in mS from the experimental
  traces. Read the center of the trace at the requested abscissa.
  If only markers exist, interpolate between the two bracketing
  experimental markers and flag the interpolation. If the experimental
  trace cannot be identified, flag the point as unreadable. Retain
  the pixel calibration and the selected points. For reading
  uncertainty allow at least a PDF point (1/72 inch) on each axis,
  including change of the trace over the horizontal range, expanding
  to cover ambiguous line thickness or overlap. This is a sensitivity
  to reading the scan. It gives no statistical bound on the apparatus.
* Report both measured and predicted components, the complex absolute
  error in mS and $|\Gamma_{\rm model}-\Gamma_{\rm measured}|$
  with $\Gamma_{\rm measured}=(Y_c-Y)/(Y_c+Y)$. Summarize the largest
  error and RMS across the five stations. Use **0.05 in complex
  reflection** as a declared engineering target at each station. This
  is a 5% change relative to the incident voltage wave, independent of
  the magnitude of the returning wave. Score the nominal value, give
  sensitivity to reading the scan separately, and retain every miss.
  The target is a study choice, independent of any laboratory tolerance.
