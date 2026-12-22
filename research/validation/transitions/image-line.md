# A balanced feed with a wider spacing

## Protocol before solving

D. Angelakos used a single wire above a conducting image plane to
study a balanced two-wire feed. The plane separates instruments and
operator from the antenna. It enforces symmetry in the ideal image
problem. This tests the **differential** response and the turn between
feeder and arm. An actual unequal pair and its common mode require
a different experiment.

Use R. W. P. King, [*The Theory of Linear Antennas* (1956)](https://doi.org/10.4159/harvard.9780674182189),
pp. 131, 135–139, 209, 214 and 219. Page numbers in the
[scan](https://chchhamradio.org.nz/wp-content/uploads/2021/11/the-theory-of-linear-anntenna-ronold-w-p-king-harvard-university-press-1956.pdf#page=153)
are higher by 18. SHA-256 for that file is
`3abead1db196c08c1f8c6dafed2a7fd7e480912647302f61c9da17d49dfef055`.
Use the straightened line with **foam supports** and the measured
apparent impedance of the antenna as an end load in Table 34.4.
Exclude the separate stub-supported antenna, the theoretical columns
and the related center-loaded line.

Prior information includes the dimensions, plots described in text,
a [later comparison by Surutka and Veličković (1976), Fig. 3](https://www.worldradiohistory.com/UK/British-Institution-of-Radio-Engineers/1976/TREE-1976-03.pdf#page=27)
describing good agreement with a two-wire calculation and the range
of the admittance curves. Reading the table headings exposed OCR of
the first row, $kh=2.2$. Report that row separately, then score all
seven remaining rows together. Record predictions and variations
before opening the full table or reading the current plots.

### Geometry and observation

* Use 750 MHz and the stated 400 mm wavelength to set the tip reach
  $h$ from the image plane. Use all eight $kh$ in Table 34.4, from 2.2
  to 4 rad. The radius is 3.17 mm. Use the 9.8 mm center height above
  the plane on p. 136, giving 19.6 mm wire spacing in the full model.
  Treat the image as exact. Omit probe slots, supports, conductor loss,
  the finite plane and laboratory.
* Use the [same bend and tip conventions](../../../experiments/lab/bench/protocol.md#apparatus-and-idealizations)
  as for the narrower Iizuka–King pair. Fix the 1 V bridge at 1.25
  wavelengths below the arm axes. This approximates the source end.
  Fit two current waves to 61 cuts over 0.25–1.00 wavelength from the
  arms. Use the solver wavenumber and refer the voltage reflection
  $\Gamma$ to the arm axes. Compare with $(Z-Z_c)/(Z+Z_c)$ using
  the published full-line $Z_c=215.4$ Ω. Report each absolute complex
  difference, RMS, maximum and count above 0.05 as in the earlier study.
* Change axial resolution and angular cutoff separately at $kh=2.2$,
  $\pi$, 4. At $\pi$ change the upper turn radius from $1.5a$ to $1.1a$
  and $2.5a$, and separately extend the line by 100 mm. Check power
  balance, common current, wave residual and fits over the first
  and last 41 cuts.
* As a secondary check, compare the largest arm current to the
  largest feeder current where the **solid** curves in Figs. 26.19,
  26.20, 26.21a and 26.22 can be identified. Use the maximum over
  the straight part of the arm divided by the sum of fitted wave
  magnitudes on the line. This removes the unknown overall scale.
  Keep the plot-reading limits separate from the impedance test.
