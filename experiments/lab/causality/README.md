# Are the coated dipole readings consistent with passivity?

**Yes, the readings admit a causal, passive response if the plots
allow a small difference in frequency scale.** A simple circuit captures
the main resonance, but misses the same two high-frequency susceptances
as the [antenna simulation](../delta/README.md). A more flexible passive
circuit reaches every reading interval. Its many degrees of freedom
leave the physical cause open.

The [figure readings](../fixture/README.md) trace an insulated dipole
experiment. Each marker gives either conductance G or susceptance B
at its own electrical length $x=L/\lambda_0$. Each has a horizontal
and a vertical reading allowance. We keep those coordinates separate
throughout. The graphs trace overlapping evidence. None provides
errors for the instrument, fixture or calibration.

## Predict the missing shoulder

Remove all B markers on the upper shoulder, from x = 0.452 to 0.490.
Keep G there and keep the remaining markers over the entire band.
Fit a series capacitor followed by a parallel resistor and inductor,
with a capacitor across the input. This circuit is passive by construction
and has one resonant pole pair.

| Plot | Withheld x | Read B, mS | Predicted B, mS | Remaining gap, mS |
| --- | --- | --- | --- | --- |
| Burke | 0.45975, 0.47800 | −4.77, −4.35 | −6.04, −5.16 | 0.94, 0.35 |
| Miller and Burke | 0.45974, 0.47758 | −4.73, −4.32 | −5.96, −5.13 | 0.90, 0.33 |
| Jiao et al. | 0.46566, 0.48539 | −4.87, −4.44 | −5.82, −5.02 | 0.81, 0.36 |

The gap accounts for the entire graph rectangle. In separate
[tests withholding G](shoulders.csv), all four Jiao shoulder markers
meet their intervals. Repeating the [same tests on a simulated dipole](controls.csv)
at those marker positions gives **zero misses** on both flanks
for both components on all three grids. The nominal solver and the
simple circuit share a shape near this resonance that the plots challenge.

## What can we infer at resonance?

These [four-element fits](fits.csv) use every marker. Resistance is the
input resistance at the fitted descending B zero. Width is the frequency
interval above half peak G divided by the peak frequency.

| Plot | Fitted zero x | Resistance | Width | Shunt C | Misses |
| --- | ---: | ---: | ---: | ---: | ---: |
| Burke | 0.43267 | 65.56 Ω | 13.69% | 0.312 pF | 8/25 |
| Miller and Burke | 0.43461 | 65.64 Ω | 13.75% | 0.335 pF | 5/24 |
| Jiao et al. | 0.43700 | 65.51 Ω | 13.66% | 0.287 pF | 7/24 |

The resistance scale near **65 Ω** recurs in the more flexible examples
below. It includes every source of real input power. The readings alone
cannot separate radiation, material loss or a transformation at the port.

| Known simulation change | Zero x | Resistance | Width |
| --- | ---: | ---: | ---: |
| Nominal | 0.42258 | 58.79 Ω | 13.01% |
| Add 0.20 pF across port | 0.42394 | 59.61 Ω | 13.01% |
| Add 5 Ω in series | 0.42258 | 63.79 Ω | 14.12% |
| Stretch x by 1.5% | 0.42892 | 58.79 Ω | 13.01% |

These are [controlled perturbations](direct.csv). Even on the nominal
antenna, with no fixture capacitor, the fitted C is 0.242–0.243 pF.
After adding a known capacitor the fit [recovers the increment](effects.csv)
to within 0.0001 pF on noiseless samples. An [exact circuit identity](method.md#where-the-capacitance-goes)
allows all that capacitance to sit inside the dipole model instead.
Assigning the fit value to the fixture would be unjustified.

## Can all four graphs agree?

Under an order-preserving match of repeated G or repeated B readings,
three of 21 Burke–Jiao pairs have disjoint x intervals. A common stretch
by 1.0037–1.0231 or an additive offset of 0.00169–0.00956 makes all
21 overlap. These alternatives already prevent a unique diagnosis of
axis transcription.

In a [follow-up construction](method.md#can-one-response-meet-all-the-boxes),
divide Jiao's x coordinates and their allowances by 1.015. Include
[40 markers from Peters and Richmond](../paper/peters_richmond.csv).
Intersect the boxes for repeated readings. A single passive network
can cross all **41 resulting rectangles**, accounting for 113 plotted
markers. It uses 37 parallel resonators, with a dominant peak in G.
This is a mathematical existence example. There is no evidence for
37 physical modes in the specimen.

One extra term at x = 0.05, around 74 MHz and well below the plot,
made the difference in this construction. We have no measurements
there. The resulting width is **12.71%**, slightly narrower than the
nominal simulation. The simpler circuit suggested a wider response.
Even the direction of broadening depends on the model.

For the next experiment, record paired complex readings across the
resonance, particularly both shoulders. Keep the calibrated plane
and specimen fixed. Extend the sweep well below resonance to constrain
the apparent capacitance. The [finite-band calculation](method.md#what-can-dispersion-test)
shows how sparse sampling can mimic a causality failure even for
a known passive network.

See the [protocol](protocol.md), [method and replay commands](method.md#reproduce).
