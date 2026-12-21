# Can an explicit coaxial launch account for the admittance discrepancy?

This research starts with the known [measurement audit](../fixture/) and
[failed comparison](../delta/). Freeze the following cases before computing
a coax-fed solution. Ohio State's measurement geometry and reference plane
remain unknown. The feed is a hypothesis. Data about stripped coax used as
radiator stock cannot identify the instrument line.

## Fixture

Use an infinite horizontal PEC flange with a circular aperture. A uniform
semi-infinite coax below it supplies a 1 V peak incident TEM wave. Retain
all axisymmetric radial modes of the discrete aperture in matching the
reflected field, including the evanescent ones. The perfectly conducting
rod above the aperture is 101.6 mm high with a flat cap. The annulus of
relative permittivity 2.3 extends flush to the top. The stock radii in mm
are a = 0.315 and b = 1.85. Include the alternate radii from Burke
(a = 0.3175 and b = 1.8542). All dielectrics are lossless.
Excite only the rotationally symmetric field.

Report equivalent dipole admittance as I/(2V), where I and V are the
TEM current and voltage at the aperture. Resolve the whole discontinuity
in the field solve. Keep tip height fixed. The free-space wavelength
coordinate x uses 203.2 mm throughout.

## Independent changes

* Start with the coaxial pin radius a, outer wall radius b and line
  dielectric matching the upper jacket. The rod continues the pin.
  The resulting characteristic impedance follows from these dimensions.
* Reduce the wall radius at fixed pin to give exactly 50 Ω in the same
  dielectric. Also check twice the original wall radius. Replace the
  dielectric below the aperture with air at the original wall radius.
* Move the lower jacket end up 1 and 4 mm without changing the pin.
  Compare a larger pin of radius 2a ending flush with the flange with
  one projecting 1 mm before stepping down to a. Leave the first 1 mm
  bare in both step cases, and compare with the original 1 mm retreat.
* Remove the jacket as a paired control. Also test a separate geometry
  with 4 mm exposed at the tip, the known strong discriminator in the
  earlier study. This tests interaction between the launch and the tip.
* Move the reporting plane by ±1 mm, ±6.35 mm and ±12.7 mm on the
  original continuation. Positive distances are into the cable and
  negative ones represent overcorrection. Apply these predetermined
  phase changes only. No adjustment of the physical dimensions or delay
  to minimize a data error.
* Compare markers from Burke, the Miller and Burke reprint and Jiao
  separately. The later numerical trace has its own label. Use the
  individual coordinates, sign convention, 0.36–0.51 band, per-marker
  uncertainty boxes, 0.05 mS numerical allowance and 0.435 split in
  [the earlier protocol](../delta/protocol.md). Compare both sides
  and the zero of susceptance. In particular inspect the last two
  upper-side B markers that defeated a simple frequency shift.

## Checks and expansion rule

Start with a single aperture and a second solution explicitly meshing a
length of line. Resolve its end launch with a local matched condition
well away from the discontinuity. Compare the de-embedded reflection at
the aperture with the mode calculation and measure the current and voltage
at interior line planes. Require complex admittance differences below
0.01 mS. Compare higher-mode cutoff with the independent Bessel root.
For radiation, integrate far-field intensity over the upper hemisphere.
Require agreement with accepted real power within 0.1% and uncondensed
equation residual below 0.0001.

As an external numerical check, use the
[Ansys vacuum monopole](https://optics.synopsys.com/hc/en-us/articles/360042050134-Coaxial-fed-quarter-wavelength-monopole-antenna).
Its radius, outer wall and height are 1.17, 2.20 and 31.25 mm. The
published FDTD example gives a minimum of |S11| near 2.133 GHz and a
maximum directivity of 5.172 dBi. Check frequency within 2% and
broadside directivity within 0.1 dB. Report the actual mismatch.
Return loss near a null is sensitive to geometry and discretization.

Screen at x = 0.40, 0.42, 0.43 and 0.46. Expand to a 0.01 grid on
the central band for all primary cases when affordable. Repeat key
cases on a refined mesh. Check direct intermediate frequencies and
crossing residuals. Require changes below 0.05 mS and a crossing step
below 0.0002 in x before interpreting the comparison. If this fails,
retain the discrepancy and investigate.

## Additional investigation after the first external check

The vacuum FDTD reference check initially sampled 2.08, 2.11, 2.133,
2.15 and 2.18 GHz. Reflection magnitude was still decreasing at 2.18,
outside the 2% window. Preserve [the first comparison](reference.csv).
Extend that sweep, refine the meridian, and check 2.133 and 2.19 GHz
against a second calculation with a vacuum Green function and flat
cap, without any exterior finite elements or absorbing layer. Check
the bare 101.6 mm element in the same way. Require agreement of complex
equivalent admittance within 0.05 mS between these methods. This is a
post-hoc diagnostic of the numerical method. It cannot turn an external
miss into a successful comparison.

The vacuum boundary calculation agreed well after treating the
near-singular static field analytically. Extend the same independent
calculation to the actual coated continuation at 0.40, 0.43 and 0.46.
Resolve the dielectric interface on its side and top including both
transmitted fields. First check the artificial interface at relative
permittivity one. Retain 0.05 mS as the discrepancy limit for these
post-hoc controls.
