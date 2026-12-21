# Can ten axial cells explain a displaced reflection minimum?

This is a diagnosis after the [failed vacuum check](../coax/method.md#external-fdtd-comparison).
We know the two answers, 2.133 GHz and 2.18747 GHz. Keep that result
and its original 2% threshold. This study asks a different question.
What does changing axial discretization alone do to the same physical
model?

Read the saved grids from the [public project](https://optics.synopsys.com/hc/en-us/article_attachments/360056050894)
linked by the [example](https://optics.synopsys.com/hc/en-us/articles/360042050134-Coaxial-fed-quarter-wavelength-monopole-antenna).
The nominal radii are 1.17 and 2.20 mm. Air and perfect conductors fill
the problem. The flat tip and plane are at 31.25 and 0 mm. Both coincide
with coordinates of the uniform axial grid, ten intervals of 3.125 mm
apart. The central transverse spacings are close to 0.1 mm. Lateral
cell shape, curved surfaces and port processing are potential differences.

1. Solve the vacuum problem on a cylindrical staggered grid. Keep the
   conductor boundaries exact. Use the dominant coax mode and include
   evanescent modes. Measure voltage reflection at the plane. Find
   its minimum over frequency, keeping the complex coefficient.
2. Start with 10 axial cells per height and roughly 0.1 mm radial cells
   at the pin. Double the axial resolution at least twice. Keep the
   transverse grid fixed during the axial comparison. Check the
   transverse resolution separately. Repeat the coarse calculation
   with a different radiation boundary. Record power crossing the air
   region and compare it with the net power at the port.
3. A shift of at least 40 MHz toward the published minimum, followed by
   motion toward the independent continuum solution on refinement,
   would make this a plausible leading cause. A shift below 10 MHz
   or of opposite sign would leave the main discrepancy elsewhere.
   Resolve any change of interpretation under transverse and outer
   boundary checks. Never claim a reconstruction of the commercial
   solver. This test isolates one common discretization choice.
4. For a positive finding, localize the sensitivity. Refine the
   vicinity of the tip and the feed separately and compare with
   refining the middle of the same pin. Check whether propagation
   error alone has the required magnitude.

## Follow-up to the five-frequency screen

The first ten-cell trial gave reflection magnitude 0.01625 at 2.13333
GHz and 0.07420 at 2.18747 GHz. Forty cells gave 0.07841 and 0.01902.
Locate the minima with direct solves on either side. Use 10 to 160
cells. For local refinement divide each selected cell in eight,
including the first two cells above the plane, four surrounding the
tip, four in the middle, and both ends. Keep the straight coax below
the aperture at the spacing of the first cell. For a lateral sensitivity
check round both radii to the nearest x coordinate and separately to
the nearest y coordinate. The actual cross section on a Cartesian grid
need not behave like either of these circles. Report both coordinates.
No diameter or length may be fitted to the article.
