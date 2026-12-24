# Single-frequency EX impedance reports

For a voltage drive (`EX 0`) with `I4 = 1`, both pinned NEC-2 programs
print the ordinary feed impedance at a single frequency and omit
`INPUT IMPEDANCE DATA`. A completed two-frequency sweep with the same
drive adds that summary. Repeating a pattern request at one frequency
does not turn the job into a sweep.

## Native control flow

Line numbers refer to the source files authenticated by the
[January 1981 manifest](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/printed/build.json) and
[NEC2DX manifest](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/fortran/build.json).

| Operation in MAIN | `nec.f` | `dx/nec2dx.f` |
| --- | ---: | ---: |
| Default to one frequency and treat FR count zero as one | 115, 177–181 | 189, 254–258 |
| Set IPED from the low digit of EX I4 and ZPNORM from F3 | 300–302 | 377–379 |
| Store the last port impedance and update the automatic scale | 612–622 | 740–750 |
| Return to input after one solve-only XQ or near-field visit | 698–712 | 841–855 |
| Return after one far-field visit or advance the sweep at label 120 | 757–762 | 900–905 |
| Print the enabled summary only after the final sweep visit | 763–789 | 906–932 |

The positive F3 case selects a fixed normalization resistance. With F3
zero, MAIN updates the peak from the stored impedance magnitudes. Both
paths bypass the summary at `NFRQ = 1`. The [synthetic controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_impedance_reports.py)
use a seven-segment wire in free space and above finite ground. At
250 MHz in free space, both builds print
50.4108 − j116.965 Ω with the option off, with automatic normalization
and with a 75 Ω reference. At 250 and 251 MHz the 75 Ω control prints
one two-row summary with source segment 4.

## Reader scope

The previous [comparison gate](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/compare.py)
recognized `I4 = 1` only in a job with a decoded sweep summary. The
[impedance reader](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/impedance_reports.py) can also verify
the narrow single-frequency case against the paired input bytes.

* Require a single job and one EX 0 drive. Match the input controls after
  GE to the echoed selectors and values at the printed precision.
  With no paired deck, leave this case unverified.
* Accept at most one FR, with a count of zero or one. The default without
  FR is 299.8 MHz. The first XQ, RP, NE or NH triggers the solution.
* Require one wire segment table, one frequency, a dielectric entry for
  finite ground and the ordinary feed, current and power tables. Match the
  drive voltage and require the first trigger to own the solution.
  Only observations may follow. An impedance summary makes this case
  invalid.
* Keep the existing [completeness checks](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/coverage.py)
  and [comparison criteria](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/criteria.md).
  A missing, duplicate or misplaced summary still invalidates a requested
  sweep. This extension gives no new coverage to mixed sources, networks,
  print suppression, EX 5 or combined diagnostic options.

The [reader tests](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_impedance_reports.py) varied the deck, trigger,
frequency, order, current rows, power budget, summary, feed value and units.
Run `python -m unittest tests.test_frequency_cards tests.test_listing_controls`
for the local controls.
A diagnostic comparison using this reader revision is separate from any
earlier registered assessment. The historical listings, frozen reader,
decision and numerical limits remain unchanged.
