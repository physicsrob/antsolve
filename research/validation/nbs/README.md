# Two dipoles over the NBS ground screen

How much signal reaches a second dipole as it rises above a metal plane?
The direct and reflected waves add at some heights and cancel at others.
The measured quantity is the **least loss over a height scan**. A prediction
at a single height can miss by many dB even with the right antenna.

R. G. FitzGerrell, [*Site Attenuation*, NBS Technical Note 1089
(1985)](https://doi.org/10.6028/NBS.TN.1089), gives both the measurements
and the antenna dimensions. [Table 1 on printed p. 8](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=14)
contains 57 measurements from one campaign. We transcribed the **meas.**
columns into [site.csv](site.csv) and kept the authors' calculations separate.
This was an open comparison. The measurements were visible before prediction.

## What happened

We ran the default Antsolve wire solver at 12,036 combinations of frequency,
polarization, separation and height. Each of the 36 scans produces **one**
number to compare with a measurement. Positive errors mean Antsolve predicts
too little received signal.

| Polarization | Comparisons | Mean signed error | Mean absolute error | Worst magnitude |
|---|---:|---:|---:|---:|
| Horizontal | 18 | −0.20 dB | 0.26 dB | 0.84 dB |
| Vertical | 18 | −0.07 dB | 0.75 dB | 1.80 dB |
| Both | 36 | −0.13 dB | 0.50 dB | 1.80 dB |

![All 36 differences by polarization and separation. Two vertical readings at 30 m fall outside the measurement budget.](error.png)

[Every selected height and loss](scan.csv) is saved. [Section 4, p. 6](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=12)
gives a worst-case measurement error budget of ±1.47 dB, dominated by the
receiver. It is a sum of allowances. It gives neither a statistical
confidence level nor a tolerance for the antenna model. **34 of 36** differences
are inside that interval. Both larger errors are vertical at 30 m separation.

| MHz | Best modeled height | Measured loss | Antsolve | NBS calculation |
|---:|---:|---:|---:|---:|
| 210 | 2.00 m | 38.5 dB | 40.235 dB | 40.437 dB |
| 311 | 6.00 m | 46.1 dB | 44.298 dB | 44.459 dB |

The two models miss in the same direction on each row. Both predicted minima
are at scan limits. The report does not tabulate measured heights or the full
measured curves. Preserve the endpoints. Extending the scan to find a closer
match would change the experiment.

[Local sensitivity checks](probe.csv) at these two heights moved the loss by
less than 0.001 dB on doubling the mesh, and by less than 0.008 dB on changing
the drive width to 5 or 15 mm or the radius to 2.40 mm, one at a time.
Across *all* 36 optima the corresponding maxima were 0.0017, 0.066 and
0.013 dB for mesh, drive and radius. These are fixed-height checks. Another
height might win on rescanning. Likely follow-ups are cable and support
coupling and the finite screen. These data alone cannot identify which
caused the misses. The large residuals have opposite signs, so a common
gain correction cannot explain them.

## Reconstruct the measurement

* Use the [antenna construction, Appendix I](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=19)
  and [ZMM1 input arrays, lines 00300–00450](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=43).
  `LEN` is **half** the dipole length from feed center to tip, in metres.
  `RT` and `RB` are radii. Use these numbers in preference to guessing
  lengths from resonance. For example, at 143 MHz each half is 490 mm.
  For the fixed tubing the text gives 4.8 mm diameter and the listing gives
  2.35 mm radius. We used the listing and checked the other reading.
* We selected the equal-radius entries whose lengths we could read.
  The 97 MHz extensible element has both radii listed as 5 mm. The
  143, 210, 311, 459 and 1000 MHz cases use fixed tubing. Taking only
  these five frequencies gives 30 comparisons and a 0.53 dB mean absolute
  difference. The 30, 44 and 65 MHz rows have differing tip and base
  radii. The last digit of the 677 MHz length is damaged in the scan.
  Retain its measured losses while leaving that cell empty. The 30 MHz
  vertical antenna would reach the plane and was omitted by NBS.
* The transmitter center is at (0, 0, 2) m. The receiver is at (d, 0, h).
  Both dipoles lie along y for horizontal polarization and z for vertical.
  At d = 3 and 10 m scan h = 1 to 4 m. At d = 30 m scan 2 to 6 m.
  Include both endpoints and use ZMM1's 1 cm computational step. In the
  [physical experiment](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote1089.pdf#page=11)
  the receiver moved continuously and a peak detector recorded the maximum.
  For lower-frequency extensions keep the vertical lower tip at least
  5 cm clear.
* The real facility had a 30 × 60 m screen, hybrid baluns and paired
  50 Ω cables at each balanced port. Use **100 Ω at both dipoles**.
  NBS took a reference reading through the feed equipment. Adding
  the balun loss to the modeled transmission a second time would bias the
  result. We use a perfect infinite plane, perfect straight conductors,
  eight intervals per arm and one 10 mm driven interval at each center.
  That width is our idealization of the connector region. The calculation
  omits the actual feed block, mast, cables, droop and screen edges.
* At each height [replay.py](replay.py) obtains the complex two-port
  admittance $Y$ and solves $(I+100Y)S=I-100Y$. The reported loss is
  $\min_h[-20\log_{10}|S_{21}(h)|]$ in dB. This includes both mismatches
  and coupling back to the transmitter. The original analytical calculation
  omits that last feedback. The comparison target is the measured reading.
  At every height we check passivity and record the worst reciprocity
  difference per scan.

## Replay

From the checkout, start with one 143 MHz solve using the project Python
environment. The first command deliberately prints only a fixed-height
prediction. The two following commands generate the complete tables.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.nbs.replay --mhz 143 --smoke
mkdir -p .build/external
python -m research.validation.nbs.replay --jobs 3 > .build/external/scan.csv
python -m research.validation.nbs.replay --probe .build/external/scan.csv > .build/external/probe.csv
~~~

The single-height result is 28.373 dB at 2 m. The same pair at the best
height, 1.16 m, gives 17.109 dB against the measured 17.0 dB. Only that
second comparison answers NBS's question. The source is the US National
Bureau of Standards. The reconstruction and its errors are our own.
