# Can we predict the change on a second antenna?

In 1981 Popović, Djordjević and Kirćanski published a measurement
with and without a sleeve on a **vertical monopole**. This is a
different laboratory and a different antenna from the OSU dipole.
It can test the transfer of our calculation without guessing how
the Ohio State apparatus was built.

Use [Figures 4(a) and 5 and the accompanying text, pp. 144–145](https://archive.org/download/radioelectronice00unse_6/radioelectronice00unse_6.pdf#page=46).
The authors describe a shift to lower frequency and good agreement
with their theory. At the time of this plan the field calculation
has access to their dimensions, text and captions. A separate reader
will trace the measured symbols without seeing our predictions.
Commit predictions before bringing the readings into this branch.
No parameters from the graph or prior antenna fits enter this solve.

## Prediction

* Extend the 3 mm radius pin of a 50 Ω coax through the plane by
  26.1 + 100.1 = 126.2 mm. Model a 6.9 mm wall radius, air in the line,
  perfect metal with a flat end and an infinite conducting flange.
  Compute the TEM impedance from the dimensions. Reference the
  **monopole** admittance to the aperture. Keep the evanescent modes.
* Leave the lowest 26.1 mm bare. Use a 2 mm thick lossless sleeve
  with relative permittivity 2.1 over the rest, flush at the tip.
  Replace this sleeve with air in the bare control. Use exactly
  the same mesh in both cases.
* Use the existing [coax calculation](../coax/method.md) within its
  checked frequency window. Compute both series from 405 through
  625 MHz every 5 MHz. Use complex impedance for linear interpolation
  and invert to get admittance. Check levels 1 and 2 at 405, 475,
  525, 575 and 625 MHz. Check the interpolated falling zero of
  susceptance with a direct finer solve for each antenna. Also
  check intervening points at 452.5, 502.5, 552.5 and 602.5 MHz.
  Require relative power error below 0.1% and changes within
  0.05 mS in complex admittance on these checks. Preserve any misses.
* Report the first falling zero of susceptance, peak conductance
  and their changes. Save absolute predictions for every frequency.
  Do not move the reporting plane or fit the geometry.

## Comparison

Our primary test is the drop in the first falling zero of susceptance
in MHz. Use linear interpolation of adjacent measured B markers of
opposite signs and repeat with the model sampled **at those marker
frequencies**. Report the effect of that sparse sampling relative
to the dense predictions. If a crossing is missing or ambiguous,
show the resulting limits. Compare with graph-reading intervals
and report the centre errors. As engineering goals use **5 MHz**
for the difference of the two zeros and **2%** for each absolute
zero. An interval straddling a limit leaves that verdict open.

Also compare the largest clearly readable G markers in band with the
predicted G at their positions. Check *every* unambiguous measured G
and B symbol fully inside the prediction band against its own graph
interval, expanded vertically by 0.05 mS for numerical error. Count
omissions, partial coverage and misses separately. Keep the markers
separate from the authors' computed curves and keep the two measured
components at their own frequencies. These intervals account for
reading the graph. They supply no estimate of fabrication, ground
extent or calibration errors. Any diagnostic after the comparison
must be labeled as such.
