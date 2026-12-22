# The first director on the three-element Yagi

Related checks · [The dipole and dielectric sphere](sphere.md) · [The cube's displaced null](cube.md)

**Two dimensions in the same NBS report lead to opposite recommendations.**
[Table 1](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=17)
gives 0.424λ for this director. [Figure 9, curve A](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=19)
gives about 0.442λ. The difference is 13.5 mm at 400 MHz. With the
chart length all three solvers predict better front-to-back rejection
when going from three to five elements, as NBS measured. The large
H-plane width error also shrinks.

| Three elements | Gain vs folded dipole (dB) | Front/back (dB) | E width | H width |
|---|---:|---:|---:|---:|
| NBS | 7.10 | 8 | 57° | 72° |
| Antsolve, Table 1 | 6.70 | 14.94 | 58.9° | 89.1° |
| Antsolve, Fig. 9 | 7.38 | 9.07 | 54.1° | 75.0° |
| Fortran NEC-2, Fig. 9 | 7.40 | 8.54 | 53.7° | 73.8° |
| OpenNEC 2.5.1, Fig. 9 | 7.40 | 8.54 | 53.7° | 73.8° |

For five elements the measured ratio is 15 dB. Antsolve gives 14.17 dB
and both native programs give 12.84 dB. Antsolve now predicts a **5.10 dB**
increase against the measured **7 dB**. The change in forward gain
moves farther from observation (+1.55 dB, previously +2.24, measured
+2.1), and the three-element E width gets worse.

## Which length belongs to the experiment?

J. L. Lawson identified the same conflict in [*Yagi Antenna Design*,
ARRL, 1986](https://books.google.com/books/about/Yagi_antenna_Design.html?id=uDmEAAAACAAJ),
[page 1-18 and Table 1.4](https://www.scribd.com/document/689222722/Yagi-Antenna-Desig-00-Un-Se).
We followed this lead after seeing the discrepancy. The
[later design table on slide 55](https://ee.ump.edu.my/hazlina/teaching_ANT/LECT_Chap4_BroadAnt.pdf#page=55)
also gives 0.442λ and the other five first directors unchanged.
We found no build record tying either length to [Fig. 14](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=22).
The [original table comparison](../yagi/README.md) stands.

Check [the readings](figure9.csv) against [the NIST scan](../documents.csv).
Use `pdftoppm -gray -r 180 -png -f 19 -l 19 nbstechnicalnote688.pdf tn`
and leave the page sideways. Count pixels from the top left. At the
0.0085λ diameter station (row about 882), read the column of each
reflector and first-director curve. Interpolate between columns 144
(0.50λ) and 806 (0.40λ). Curve A is at 530, giving 0.4417λ. Match by
boom length and director count because B and C swap labels. All other
first directors and all reflectors agree within our visual allowance
of 0.001λ (about seven pixels). The tests keep those dimensions and
every later director fixed. Widths use the numbers printed in Figs. 14–19.

| Antsolve mean absolute error | Gain, six | E width, six | H width, six | Strongest rear lobe, 12 cuts |
|---|---:|---:|---:|---:|
| Table 1 | 0.29 dB | 1.6° | 4.7° | 1.85 dB |
| One director changed | 0.27 dB | 1.8° | 2.4° | 0.87 dB |

The [full results](yagi.csv) use the [same 0.25° cuts](../yagi/sector.md)
and [folded reference](../../../compatibility/validation/nbs.md).
The five-element H-plane rear lobe still differs by about 2 dB.
The six-element H width misses by 5.5°. NBS gives no error bars for
the patterns. Its 0.5 dB gain accuracy cannot rank these solvers.

## Why the rear lobe changes

Sum Antsolve's center currents times segment length projected along the
rods. Relative to the folded driver, the director's current moment
changes from 0.599 at −145° to 0.683 at −162°. Both parasitics respond.
With reflector and director moments R and D, approximate the H-plane
field by $1+R e^{-ju}+D e^{ju}$, where $u=0.4\pi\cos\alpha$ and α
is measured from forward. The back field grows from 0.222 to 0.353
in driver units, while the forward field falls from 1.242 to 1.003.
These ratios isolate interference. Gain uses accepted power for
normalization. This simple sum recovers both full-solver ratios
within 0.02 dB and both H widths within 0.15°.

Does that sum also match the rest of the H cut? Read the
[dashed curve](h14.csv) at every labeled nonzero angle in Fig. 14,
keeping both sides. Use the [same 180 dpi coordinates](../yagi/sector.md#how-to-check-the-readings),
interpolate across short gaps in the dashes, and take rows 886 and
1084 as 0 and −20 dB. The mean absolute error over 12 points falls
from 4.7 to 1.1 dB. Dropping both rear endpoints still gives 4.3
versus 1.2 dB. This ranking survives a 1 dB allowance on each
reading and the 0.441–0.443λ chart controls. Both 90° readings
get slightly worse. The right and left levels there differ by 2.4 dB.

At the [320 m range](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=11)
the direct path from a point at distance $s$ from the driver center
differs from the plane-wave approximation by at most $s^2/(2R)$,
where $R$ is the range to the driver. Across the actual deck endpoints
this allows 0.042° of phase error for three elements and 0.172° for
five. The longest array allows 6.8°. For the three moments, using the
full transverse electric dipole field at 320 m changes both front/back
ratios by less than 0.005 dB and both H widths by less than 0.003°.
This isolates wavefront curvature in free space.

[Antsolve controls](controls.csv) separate other assumptions.

* With [the previous feed and mesh changes](../yagi/README.md), the
  chart case gives 9.02–9.09 dB. Reading 0.441λ or 0.443λ gives
  9.40 or 8.74 dB. The close-wire warning still applies.
* At [3λ height](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=11)
  above a perfect conductor, comparing azimuths 0° and 180° at the
  same 1°, 5° or 8° elevation gives 9.10–9.15 dB with the chart
  length and 14.69–14.83 dB with the table length. Horizon gain
  vanishes in this model. Terrain, matching hardware and range
  geometry remain uncertain.
* [Section 3.1](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=12)
  describes a nonconducting plexiglass boom. As a sensitivity test
  we shortened or lengthened **all** parasitics by 0.005λ, the
  scale of the [aluminum design example](https://nvlpubs.nist.gov/nistpubs/Legacy/TN/nbstechnicalnote688.pdf#page=27).
  On Table 1 the resulting ratios are 15.45 or 13.44 dB for three
  elements, 18.82 or 10.74 dB for five. A common shift can reverse
  the ranking while missing the measured levels. We do not assign
  either shift to the actual support.

## Replay

Run from the checkout. The [offline tests](test_yagi.py) use only
the standard library. For fresh [solutions](yagi.py) set the
[reference executable paths](../expanded/replay.md#executables).
Omit `--native` and both paths for Antsolve alone.

~~~sh
python -S -m unittest research.validation.patterns.test_yagi
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m research.validation.patterns.yagi --native "$ref" "$onec"
python -m research.validation.patterns.yagi --controls
~~~
