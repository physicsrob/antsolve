# How far did the OSU dipole markers move?

**Most of the apparent resonance shift is visible away from resonance.**
A constant horizontal shift of +0.008875 in $x=L/\lambda_0$, estimated
from 15 off-peak symbols in the 1982 and 2001 graphs, predicts the later
positions of six withheld symbols to 0.000962 RMS. For an 8-inch dipole
those distances correspond to 13.1 and 1.4 MHz. This gives a reason to
keep the editions separate when testing a solver. We cannot assign the
shift to a particular author or recover the original frequency log.

We compared the measured symbols in
[Peters and Richmond 1982, Figs. 8–9](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43),
[Burke 1989, Fig. 14](https://archive.org/download/DTIC_ADA215345/DTIC_ADA215345.pdf#page=53),
[Miller and Burke 1991, Fig. 10](https://www.osti.gov/servlets/purl/6257171#page=62)
and [Jiao, Jin and Shang 2001, Fig. 7](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=6).
We froze the [protocol](protocol.md) before seeing the
[1982 readings](../paper/peters_richmond.csv). The
[other three digitizations](../fixture/README.md) were already known.
The 1991 reproduction provides a check on how closely two readings of the
same drawing agree. These publications share evidence from one experiment.

## Six landmarks held out of each fit

Match conductance $G$ and susceptance $B$ separately by order and similar
ordinate. Halving and doubling the matching limits gave identical labels.
Leave out three points near peak $G$ and three near the descending zero
of $B$. Use the remaining common points to predict the six later
coordinates. A shift adds a constant, a scale multiplies by a constant and
an affine map does both. Each coordinate has its own fit.

| Earlier → later | Common | Fitted shift in x | x RMS unchanged | Shift | Scale | Affine | Ordinate RMS, unchanged → affine (mS) |
|---|---:|---:|---:|---:|---:|---:|---:|
| 1982 → 1989 | 25 | +0.002928 | 0.003305 | 0.001268 | 0.001269 | 0.001268 | 0.067 → 0.046 |
| 1982 → 1991 | 24 | +0.002507 | 0.003143 | 0.001477 | 0.001515 | 0.001475 | 0.043 → 0.031 |
| **1982 → 2001** | **21** | **+0.008875** | **0.009405** | **0.000962** | **0.001129** | **0.001047** | **0.150 → 0.030** |
| 1989 → 1991 | 24 | −0.000410 | 0.000953 | 0.000926 | 0.000920 | 0.000919 | 0.040 → 0.025 |
| 1989 → 2001 | 21 | +0.005704 | 0.006363 | 0.001001 | 0.001070 | 0.001118 | 0.108 → 0.046 |
| 1991 → 2001 | 21 | +0.006100 | 0.006616 | 0.000837 | 0.000813 | 0.000846 | 0.121 → 0.041 |

For 1982 → 2001, 15 of the 21 raw horizontal intervals are disjoint.
Both a pure translation and a pure scale can reconcile all 21 pairs.
The additive shift fitted on the outer points leaves 0.001231 RMS at the
$G$ peak and 0.000578 at the $B$ crossing. Matching to the previous or
next symbol instead pushes the held horizontal RMS above 0.0149 for
every pair of editions even with a free affine fit.

All raw vertical intervals overlap between matched symbols. The 1982 →
2001 vertical fit $y'=-0.0731+1.01987 y$ in mS improves center agreement,
but matching itself uses the ordinates. The plots do not require a vertical
correction. All intervals here describe **reading the plotted ink**.
They omit copying before publication, instrument errors, calibration plane
and actual specimen variation.

## Did the sweep use round frequencies?

At $L=0.2032$ m, convert $x$ to $f=299.792458\,x/L$ in MHz.
Count a marker if its horizontal interval contains a multiple of the
proposed step. This asks only about individual marker positions. A hit
does not identify a setting or a corresponding marker of the other
component.

| Plot | Markers | 50 MHz hits | 25 MHz hits | 25 MHz expected at random phase | 12.5 MHz hits |
|---|---:|---:|---:|---:|---:|
| 1982 | 40 | 32 | 39 | 27.5 | 40 |
| 1989 | 25 | 17 | 24 | 15.6 | 25 |
| 1991 | 24 | 16 | 23 | 17.3 | 24 |
| 2001 | 24 | 2 | 2 | 7.0 | 14 |

All 15 extra 1982 markers outside the Burke correspondence lie within
their reading allowances of a 50 MHz multiple (2.71 MHz RMS distance).
This additional breakdown is suggestive of coarse spacing. It leaves
room for other origins. Of 200 equally spaced phases of that grid, 38
cover all 15. For 1982 the finer 12.5 MHz grid covers every marker at
**every** phase. These phase counts have no probability interpretation
for the historical sweep.

A stricter check uses a fixed [stepped pattern](protocol.md#hypothetical-frequency-grids)
with 50 MHz outer spacing, 25 MHz inner spacing and one extra midpoint.
With no adjustment, the pattern fits the 1989 and 1991 intervals.
For 1982, peak G4 falls 10.19 MHz from the proposed label, beyond the
7.69 MHz reading allowance. For 2001, even a free affine map cannot
reconcile all 21 intervals. The exact schedule remains unknown.

The pattern does capture relative spacing. An affine fit determined
only by the outer labels predicts the interior markers to 3.84–4.49 MHz
RMS across editions. Moving only the interior labels by +12.5 MHz
worsens this to 14.92–16.42 MHz. Moving **all** labels by +10 MHz or
multiplying all by 1.02 yields the same affine predictions as the original
pattern. No affine registration can distinguish those absolute scales.

## Could 200 mm versus 203.2 mm explain it?

The [post hoc check](scales.md) finds a coincidence worth recording.
The horizontal affine slope from 1982 to 2001 is 1.01473 with a +0.00250
intercept. The through-origin fit gives 1.02031. A factor of 1.016
($203.2/200$) gives 15 of 24 Jiao hits at 25.4 MHz spacing, up from
2 at 25 MHz. Applied to the stepped pattern, it gives 3.39 MHz RMS on the
interior. Only 3 of 301 nearby factors do as well. **Seven of 21**
fixed labels still miss the plotted intervals.

For the direct comparisons to 2001, every scale between 1.0071 and
1.0204 works within both coordinate allowances for all three earlier
editions. The same scale freedom even extends to the vertical axis,
where changing the length conversion has no direct role. Both
[Peters and Richmond](https://archive.org/download/DTIC_ADA124364/DTIC_ADA124364.pdf#page=43)
and [Jiao et al.](https://engineering.purdue.edu/~djiao/publications/RadioSci_characteristics.pdf#page=7)
give 203.2 mm. Substituting 200 mm in $x=fL/c_0$ at fixed $f$ would
move symbols left, while Jiao's are farther right. Keep the published
dimensions and evaluate each plot at its own abscissas.

## Replay

Run from the repository root with standard-library Python. Add
`--write` to the first command to regenerate the tables.

```sh
python3 -m experiments.lab.registration.study
python3 -m unittest experiments.lab.registration.test_study
```

* [labels.csv](labels.csv) lists zero-based symbol indices in increasing
  $x$ within each component. Blank labels have no Burke counterpart.
* [comparisons.csv](comparisons.csv) gives $v=a+bu$ and residuals
  $v-a-bu$ on withheld points. `outside` counts held intervals missed by
  that specific map. `feasible` checks whether *any* map in that family
  can reconcile all intervals, including calibration points. The bounds
  apply to $a$ for shifts and $b$ for scaling or affine fits. The
  wrong-label controls withhold by source and also exclude any held
  targets from calibration.
* [grids.csv](grids.csv) includes extra rows for unmatched symbols.
  Expected hits sum $\min(1,2\,df/\mathrm{step})$ over the symbols.
  The phase scans shift the entire grid together.
* [scales.csv](scales.csv) compares fixed ratios. `as_good` counts
  nearby factors matching or improving the 1.016 score.
