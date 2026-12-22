# Raising the ground system of a 40 metre vertical

Rudy Severns, N6LF, varied the height of the base and all four radials
together. His [QEX article, March/April 2009, Part 3, segment one,
Tables 1 and 2](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Mar-Apr%202009%20Ground%20systems%20part-3.pdf#page=2)
gives a useful test at 7.2 MHz. An antenna can predict the right sign of
a change and still get its size wrong.

| Height | Measured feed impedance | Antsolve | R error | X error |
|---:|---:|---:|---:|---:|
| 6 in | 43 + j6.4 Ω | 40.45 + j9.04 Ω | −2.55 Ω | +2.64 Ω |
| 12 in | 40.6 + j0.08 Ω | 39.21 + j1.42 Ω | −1.39 Ω | +1.34 Ω |
| 48 in | 34.8 − j9.7 Ω | 34.71 − j10.79 Ω | −0.09 Ω | −1.09 Ω |

Antsolve gets the decrease in resistance and the change from inductive to
capacitive. **From 6 to 48 inches the measured change was −8.2 − j16.1 Ω.
We predict −5.73 − j19.83 Ω.** A constant correction at the feed cannot
remove that difference. The setup was known when we made these predictions.
The author reports repeating the sequence on different days but gives no
per-day scatter for the tabulated impedances. These are three readings in
one comparison, with no defensible pass threshold.

## Which dimensions can we trust?

* Segment one specifies a 33.5 ft aluminium vertical and 33 ft insulated
  18 AWG radials. The model places four horizontal, straight wires at
  90° intervals. The top is 33.5 ft above the radial hub, including a
  100 mm source interval. Use bare, perfectly conducting wires with a
  nominal core radius of 0.512 mm from the [American Wire Gauge
  table](https://nvlpubs.nist.gov/nistpubs/Legacy/HB/nbshandbook100.pdf#page=19).
  The article does not specify jacket thickness and permittivity or the
  precise feed dimensions. We omit the base hardware, jacket, choke and
  feed cable. The bare wire is a limitation for wires this close to soil.
* [Part 1](https://www.antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20ground%20systems%20part%201.pdf)
  describes calibration at the antenna terminals and choke impedance over
  3 kΩ at 7.2 MHz. [Part 2](https://antennasbyn6lf.com/ARRL_articles/QEX%20Jan-Feb%202009%20Ground%20systems%20part-2.pdf)
  gives a **ground probe** estimate of εᵣ ≈ 30 and σ ≈ 0.015 S/m at the
  author's site and a 1 inch average tube diameter for a similar vertical.
  We borrow those values. They are neither a same-day soil profile nor
  a measured tube schedule for Part 3. Use the Antsolve wire solver with
  Sommerfeld ground and maximum initial interval length 0.65 m.
* We exclude the 137 + j14.9 Ω reading with four radials lying on the
  ground. The wire jacket, soil contact and local profile matter too much
  to treat a bare wire at zero height as that setup. A [separate
  study of insulated radials touching soil](../contact/README.md) tests
  this reading and the sweep from 4 to 64 wires. We also exclude
  segment two with different lengths. At 48 inches the published relative
  currents range from 0.235 to 0.271. Our ideal fourfold symmetry enforces
  equal division and cannot explain that spread.

## What changes the answer?

[All 18 predictions](results.csv) vary one input at a time, with no fitting.
The second column reports the largest complex change from the nominal
prediction at any of the three heights. The last column shows the sensitivity
of the quantity of interest.

| Variant | Largest change in Z | Z at 48 in minus Z at 6 in |
|---|---:|---:|
| Nominal | — | −5.73 − j19.83 Ω |
| Subdivide each interval in two | 0.004 Ω | −5.74 − j19.83 Ω |
| Radials 33.5 ft | 2.76 Ω | −5.78 − j19.79 Ω |
| Source 50 mm | 0.06 Ω | −5.77 − j19.82 Ω |
| Tube 0.75 in | 0.69 Ω | −5.67 − j19.83 Ω |
| Soil εᵣ = 13, σ = 0.005 S/m | 3.16 Ω | −5.60 − j18.64 Ω |

The longer radial is a check on the article's later comparison with
33.5 ft. The other soil is an illustrative contrast. The
[2016 low-dipole paper, Example 2](https://antennasbyn6lf.com/ARRL_articles/QEX%20Nov-Dec%202016%20Soil%20characteristics%20using%20low%20dipole.pdf)
infers soil from antenna impedance with NEC-4. Using the resulting soil
to validate that same impedance would be circular.

The height difference removes most of the sensitivity to radial length.
A good follow-up would be a measured wire cross section and a ground probe
profile for the exact run. Without those we cannot apportion the remaining
error between the ground model and the apparatus.

## Reproduce

From the checkout with the project interpreter, run the first point before
the full calculation. For parallel runs, `--height-in` takes 6, 12 or 48.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.radials.replay --smoke
python -m research.validation.radials.replay
~~~
