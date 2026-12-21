# Can the published readings come from one passive resonance?

The disagreements with the earlier antenna simulations and the digitized
points are known. Set these comparisons before fitting. Withholding
markers here tests interpolation and prediction on an existing graph.
An independent experiment would be stronger.

## Observations

Use [the three figure readings](../fixture/README.md) separately. Retain
all measured G and B points including outer wings. Their frequencies are
their own. No complex admittance pairs are assumed. Let x be full length
in wavelengths and use 203.2 mm, 299.8 Mm/s and the positive exponential
time convention. Use the horizontal and vertical graph allowances dx and
dy. They are reading allowances, without known probability distributions.
Allow each reading its own horizontal displacement within dx during
fitting. Minimize the sum of squared horizontal and vertical displacements
in units of dx and dy. For the final comparison evaluate the whole curve
over x ± dx against the vertical interval. Report disjoint intervals,
their gap in mS and errors at the plotted positions separately.

## Tests

1. Fit one series RLC, then the [electric dipole circuit in Fig. 1](https://fides.fe.uni-lj.si/~arpadb/rnv/antenna-model.pdf#page=1)
   with a series capacitance and a resistor in parallel with an inductor.
   For each, test the addition of a shunt capacitor. Use nonnegative
   elements. Constrain the natural frequency to x = 0.36–0.50, the
   conductance at that frequency to 5–30 mS, pole Q to 2–20 and the
   added capacitance to 0–2 pF. These are broad model choices, not
   claims about the specimen. Report boundary hits. Compare the first
   descending zero of B, effective input resistance there, G peak and
   full width at half peak. Check the equivalence between a shunt C
   and an internal capacitor in the four-element circuit of Fig. 3.
2. Hold out one component on one shoulder at a time, removing all G
   or all B in x = 0.370–0.413 or 0.452–0.490. Predict the withheld
   readings. Also remove one reading at a time across the whole graph.
   Keep the four models visible. A fitted curve that misses some boxes
   or whose prediction fails on a flank does not disprove passivity.
3. Resample the [nominal simulated sweep](../delta/method.md) at each
   graph's original x values using local complex impedance interpolation.
   Compare the same fitting errors and predicted width. Repeat with
   known changes separately, a 0.20 pF shunt, 5 Ω series resistance
   and an apparent 1.5% stretch of the frequency axis. Compare fits
   between plots with the same transformation to separate sampling
   effects from the size of the imposed change.
4. Compare x differences for likely repeated same-component markers
   in Burke and Jiao, preserving order. Test whether one horizontal
   scale or offset can leave the matched graph boxes overlapping.
   Exact frequency scale and physical length cannot be separated on a
   dimensionless plot.
5. Calculate the principal-value dispersion integral from G over only
   the observed interval. Compare piecewise linear and shape-preserving
   cubic interpolation. Keep unknown positive spectral weight outside
   the interval. It gives a monotonicity condition on the residual in
   B/x. Test this diagnostic on the nominal sweep with sparse and dense
   sampling before interpreting a failure. Report any later extensions
   of this protocol separately.

Keep the input response, fixture properties and radiation mechanism
distinct. Neither agreement nor disagreement with a small circuit family
uniquely assigns a physical cause.
