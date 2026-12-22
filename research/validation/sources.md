# How to choose the next external test

A useful paper describes what was built, what was varied, what the
instrument actually recorded and the plane where the numbers apply.
A geometry with a plotted NEC result can check compatibility. It cannot
answer whether the antenna behaved that way. Here are the sources worth
keeping beyond the [worked comparisons](README.md). The
[document manifest](documents.csv) records file fingerprints for
the primary PDFs we used.

## What to use when the apparatus is unavailable

[IEEE 1597.1-2022](https://standards.ieee.org/ieee/1597.1/6671/) describes
several legitimate comparisons for computational electromagnetics.
[Dawson, Robinson and Konefal (2004)](https://eprints.whiterose.ac.uk/id/eprint/180108/)
discuss matching the experiment and metric to the specific question.
The following is our application to Antsolve. It does not claim standards
certification.

| Question | Practical test | What could still be wrong? |
|---|---|---|
| Did we implement the equation correctly? | Impose a known current, generate the forcing independently and test the predicted order of convergence under refinement. | The physical model and its boundary conditions. |
| Does the field calculation reproduce a known solution? | Use a dielectric sphere in a plane wave and beside a point dipole. Check complex scattered field, absorbed power, reaction at the source and displacement derivative. | Junctions, ends and real material data. |
| Does the result depend on the formulation? | Compare the same finite panel as surface currents and as polarization distributed through its volume. Match dimensions, source aperture, phase sign and port current definition. | Both calculations may omit the same hardware. |
| Does the calculation obey Maxwell's constraints? | Check reciprocity, passivity, work at every port, radiated plus dissipated power and complex flux on nested closed surfaces. Refine field integration separately from current mesh. | A wrong geometry can conserve power exactly. |
| Does the specified design change work? | Use measured differences on the same hardware. Keep the measured frequency samples, fixed calibration and an unchanged control. | A shift in the launch or environment can masquerade as an antenna change. |

For method-of-moments code verification, [Freno et al.](https://arxiv.org/abs/2012.08681)
manufacture both current and kernel to isolate discretization error.
[Their later EFIE work](https://www.sandia.gov/research/publications/details/code-verification-for-practically-singular-equations-2022-12-01/)
addresses singular-integral verification. A useful first target here
would be an open sheet with a prescribed tangential current that vanishes
normally at its rim. Compute its forcing separately. Multiplying the
discrete matrix under test by the desired answer would check little beyond
the linear solver. Keep tests with the physical singular kernel too.

The project already has [a Mie comparison](../../experiments/joint/solid/README.md)
and [a separate volume formulation](../../experiments/field/panel/README.md).
In the sphere test the same number of triangles produced very different
errors when the approximating surface enclosed a different volume.
Check actual volume, wire clearance and boundary locations alongside
numerical refinement. For complex power, include field energy and material
terms inside the surface. A local reactive flux or a backward component
of the Poynting vector alone gives no violation of conservation.

## Additional measured cases, in priority order

### A line near other conductors

[Lansink Rotgerink, Serra and Leferink (2021), Figs. 2, 5 and 8](https://pure.tue.nl/ws/files/182519725/Multiconductor_Transmission_Line_Modeling_of_Crosstalk_Between_Cables_in_the_Presence_of_Composite_Ground_Planes.pdf#page=7)
compare near-end crosstalk in free space and over aluminium or carbon
fiber. In Fig. 8 use the **dotted** lines. Start with air versus aluminium.

* Make two parallel pairs 1.8 m long. Wire radius is 0.55 mm. The
  within-pair spacing is 2.2 mm and pair centers are 20 mm apart.
  Axes sit 4 mm above a 1.8 × 1 m aluminium sheet 1.5 mm thick.
  The article uses 100 Ω differential terminations at both ends and
  characterizes the common-mode connection. The baluns were calibrated
  over 100 kHz to 440 MHz.
* Compare the low-frequency slope of near-end crosstalk in dB, the
  change on adding the plane and the first minimum. The simulation's
  homogeneous εᵣ = 2.5 represents insulation and spacers approximately.
  End splay at the boards, common-mode impedance and insulation geometry
  must be resolved before using individual null depths as thresholds.
* For direct loading by an antenna, retain
  [Iizuka and King (1962)](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn6p775_A1b.pdf#page=2).
  The [existing replay](../../experiments/lab/bench/README.md) missed the
  proposed complex reflection target on four of five central readings.
  Keep this negative result alongside the [Cambridge transmissions](modes/README.md).

### Dipole height and finite ground

[Mann (1993), Section 6.3, Table 6.1 and Figs. 6.8–19](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=268)
varied the height of a horizontal dipole from 0.60 to 4.00 m in 2 cm
increments. There are 171 heights at each of 12 frequencies from 20 to
100 MHz. The thesis describes the sweep. It supplies graphs in place
of a table of all 2,052 measurements. Use the **measured** impedance
traces. The inferred ground reflection is downstream of a model.

Use 6.35 mm diameter brass elements, center-to-tip lengths from Table
6.1 (1,433 mm at 50 MHz, 710.5 mm at 100 MHz). At 20 MHz use the
as-built 3,519 mm half-length in the text instead of the calculated
3,609 mm in the table. Account for the 18 mm feed gap, the author's
0.5 pF support correction and height setting uncertainty of ±4 cm.
Check positions of extrema before their exact magnitudes. In Section 5.4,
Tables 5.3–6 also give minimum insertion losses at 3 and 9 m. Source
and load mismatch corrections enter that experiment. The NBS matched
transmission calculation alone would not reproduce it.

[Maley and King (1962), Part I, Sections 3 and 4, Figs. 5–6](https://nvlpubs.nist.gov/nistpubs/jres/66D/jresv66Dn2p175_A1b.pdf#page=3)
used a quarter-wave monopole above a water tank roughly 3.7 m square
and 5–8 cm full. At 4.2 GHz the quoted complex relative permittivity is
72 − j15. Compare the change in R and X when adding radial wires to the
hub disk. The measured curves are **dashed**. Test the zero-wire
baseline and vary wire count and outer radius independently. The fluid
surface, hub and return contact make this a future interface test.
An elevated wire separated from soil by an arbitrary gap would change
the experiment.

### Antenna next to an object

The most useful material comparison is tucked into a
[calibration appendix](liquid/README.md). The same antenna faces two
liquids of measured permittivity and conductivity. Comparing the change
in impedance reduces the effect of uncertainty in the antenna length.
For a solid of known dimensions use the [Ohio State loop](loop/README.md).
For a literal wall, the following measurements are less fully specified.

[Asthan et al. (2024), Figs. 2–5](https://research.utwente.nl/files/457363208/In-Situ_Investigation_of_Antenna_Behavior_in_Close_Proximity_to_Objects_A_Practical_Approach.pdf#page=2)
measured a telescopic dipole near a metal wall, concrete wall and absorber.
The 200 and 460 MHz dipole cases cover distances to one wavelength.
They report maximum changes in S₁₁ of 14.06 and 12.12 dB near metal
and 5.20 and 3.74 dB near concrete. The 900 MHz measurements are on a
discone. Useful for an expected ordering and approximate scale. We
could not establish the exact dipole section schedule, wall composition,
reinforcement and complex permittivity from this report. Resist the
temptation to tune an assumed wall until the return loss agrees.

For isolated dielectric scattering, [Institut Fresnel's 3D database](https://www.fresnel.fr/3Ddatabase/parameters.php)
describes spheres and cubes measured from 3 to 8 GHz, including two
25 mm cubes with εᵣ = 2.3. Access and publication conditions apply.
We checked the public specifications only. The
[Ohio State loop](loop/README.md) supplies publicly readable evidence
of dielectric loading **back at the port**, a different observable.

## Other calculations to keep separate from measurements

* The [IEEE EMC TC-9 antenna calibration problem](https://ewh.ieee.org/cmte/tc9/Problems/Problem-5-3-1-1-AntennaCalibration-PROBLEM-DESCRIPTION.pdf)
  specifies 600 MHz half-wave dipoles, wire radius λ/1000, 1 m transmitting
  height, seven receiver heights and four grounds. Follow its 1 pW
  radiated-power normalization and field units. It does not define
  the NBS minimum-insertion-loss measurement.
* [TC-9 problem 5.3.1.2](https://ewh.ieee.org/cmte/tc9/Problems/Problem-5-3-1-2-AntennaCouplingToTransmissionLine-PROBLEM-DESCRIPTION.pdf)
  asks for monopole impedance and current in a nearby grounded line with
  a short and a 1 kΩ termination from 1 to 30 MHz. This is a useful
  independent comparison for a feed line interacting with an antenna.
  The geometry document gives no measured target.
* For a 50 mm slab and εᵣ of 2.5, 5 and 10 the
  [Missouri–Rolla report](https://ewh.ieee.org/cmte/tc9/Problems/P1597-problem5.3.4.2-REPORT-UMR.pdf)
  identifies the companion [waveforms](https://ewh.ieee.org/cmte/tc9/Problems/P1597-problem5.3.4.2-UMR-DATA.zip)
  as finite-difference simulations. Compare the plane-wave phase delay,
  obey the boundary assumptions and separate first arrival from multiple
  reflections.

## Preserve the original campaigns

The [NBS Yagis](../../benchmarks/nbs/README.md) are useful for forward gain,
beamwidth and front-to-back ratio. Retain the measured reference dipole.
For coated antennas there are three distinct questions.

* [Ohio State](../../experiments/lab/paper/README.md) gives an absolute
  admittance curve. [Later comparisons](../../experiments/lab/independent/README.md)
  reuse the measurements. Count them once.
* [Belgrade](../../experiments/lab/belgrade/README.md) gives a second
  experiment. The apparent discrepancy in sleeve shift shrinks substantially
  when simulated and measured curves are sampled at the same sparse points.
* [York](york/README.md) tests a local support and
  [Cambridge](cutback/README.md) isolates propagation along a uniform
  coating. Neither one determines the actual feed geometry of the Ohio
  State antenna.

Treat a new drawing of the same observations as a transcription check.
Track independent laboratories, apparatus, calibration and materials.
A thousand correlated samples in a frequency sweep do not amount to
a thousand independent antennas.
