# How much of the imbalance can a tapered metal launch explain?

This is an open reconstruction of an existing [Cambridge
comparison](../modes/README.md). We know its summary of the measured data.
A pilot on two and three conductors at 500 MHz established the approximate
cost. Set the following geometry, controls and scores before the sweep.
No adjustment to the measured response.

Use uncoated wires 500 mm long and 0.5 mm in diameter. Wire 1 is 10 mm
from wire 2, wire 3 is 20 mm beyond wire 2. Compare the first two alone,
then all three. Fit a matching pair of 130 × 80 mm planar launchers to
**each** wire. Orient all boards parallel, stacked transversely to the wire
array. [Schaich pp. 49–50](https://api.repository.cam.ac.uk/server/api/core/bitstreams/79081e96-df7b-4172-9fac-924f4e24e8f1/content#page=61)
shows the taper and gives the trace width and mouth opening. [Pages
127–128](https://api.repository.cam.ac.uk/server/api/core/bitstreams/79081e96-df7b-4172-9fac-924f4e24e8f1/content#page=139)
give the instrument setup and wire numbering.

- Use a continuous PEC sheet, modeling each 0.25 mm radius wire as a 1 mm
  ribbon, the [same approximation](../loop/README.md#from-the-apparatus-to-the-model)
  used for the loop. Assume a linear join to the 2.5 mm board trace over
  the first 2.5 mm of wire at each end. Model both outer flares, so the
  antenna includes a physical return for each port. Omit FR4, copper
  loss, SMA bodies, test leads, jig and bench. Treat the changes these
  make to the launcher delay and coupling as unresolved.
- Approximate the taper from Fig. 3.12(a). Assume a 5 mm long drive pad
  at the narrow end, with uniform 1 V rise toward the center trace on
  **each** 0.25 mm slot bridge. Flare the full opening between the returns
  from 3 to 75 mm as $3 + 72 (e^{4t}-1)/(e^4-1)$ over the remaining
  125 mm. This gives about 4.9, 11.6 and 28.6 mm at ¼, ½ and ¾ along
  the flare. The exact gap and aperture law are unknown.
- Use every tenth frequency index from 0 through 100 on the recorded
  50 MHz–15 GHz grid. This gives 11 points below 1 GHz, including
  samples near the 500 mm wire's first three half-wave multiples in air.
  Compare the complex transfer matrix at the 50 Ω terminals, no plane
  correction. Use each Touchstone file's measured forward transmission,
  with reverse transmission as a separate reciprocal estimate.
- Use $(1,-1)/\sqrt{2}$ on the first two inputs, all other incident
  waves zero. For received pair $y$, compare $d=(y_1-y_2)/\sqrt2$,
  $c=(y_1+y_2)/\sqrt2$, and $|c|^2/(|c|^2+|d|^2)$. The last quantity
  is the existing common power fraction. Report median levels in dB
  with a separate exact symmetry result on the two-wire model.
  Compare the normalized complex ratio $c/d$ and $H$ with absolute
  differences, and compare the common level in dB at identical
  frequencies. Include the independent ±2° source phase controls.
- For three wires repeat indices 0, 50 and 100 with more triangles
  and separately with increased integration order. Check reciprocity,
  passivity and mirror symmetry on the full scattering matrix.
  Numerical movement tests the stability of these predictions.
  The omitted substrate and feeds limit any physical attribution.
