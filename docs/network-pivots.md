# Small network pivots

Both NEC-2 programs print a `PIVOT` warning when the **squared magnitude**
of an elimination pivot falls below `1e-10`. In the network section this
concerns only terminals without prescribed voltages. A warning can occur
even for one floating terminal with a perfectly well-conditioned scalar
equation.

Let `Y` be the [wire plus circuit admittance](networks.md), `F` the floating
terminals in order of first appearance, and `s` their segment lengths in
wavelengths. The historical `NETWK` routine uses unit applied fields.
After accounting for its transposed storage, the matrix passed to
`FACTR` is `-Y[F,F] @ diag(s)`. Thus each column has its own scale.
The [shared elimination routine](../antsolve/kernels/factr.py) selects the
last row attaining the largest squared modulus at each step. The reported
integer is the one-based step. The value uses eight decimal places in
exponential notation.

`result.solution.network_pivots` contains the unrounded warning pairs.
The [network solver](../antsolve/networks.py) computes them from a detached
copy of the small block. The voltage solve, its derivatives and the
conditioning checks still use the physical admittance matrix. The listing
places warnings after any asymmetry diagnostic and before the connection
table. This implementation covers network equations only.

## Checks

The [six synthetic controls](../tests/test_network_pivots.py) use two or
three dipoles with 8 or 11 segments in total. They exercise a sweep across
the cutoff, two small pivots, a row exchange, a regular line and the
placement after an asymmetry report. Both pinned Fortran builds agreed
with all 14 warning rows and their positions across 12 runs. The independent
comparison reader at the time of this check accepted 10 complete reports.
It rejected both original reports with an asymmetry diagnostic immediately
followed by a pivot warning. Those two were checked directly against the
original lines.

An independent 51-frequency transmission-line example,
`xnec2c-0ccef1f7c33ba234`, was replayed in the candidate against its
original archived listings. Both layouts emitted 18 warnings from
48.6 to 52.0 MHz. The fixed-column comparison passed. All numerical tables
passed in the free-field comparison. The layout check compared the warnings
as literal text and found one last-place difference at 48.8 MHz. The
original printed `6.90585522E-11` and the candidate printed `6.90585523E-11`.

The shared factorization was also checked by reading and writing saved
systems with the two native programs. All 12 synthetic checks passed,
covering all five storage cases. The segment counts ranged from 7 to 94.

Run the offline checks with `python -m unittest tests.test_network_pivots`.


## Development reader extension

The [diagnostic reader](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/asymmetry_reports.py) and
[comparator](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/compare.py) add a separate
development check for network pivots. The original
[comparison rules](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/acceptance/criteria.md) and the
measurements above are unchanged.

* The warning block must immediately follow the last network declaration
  or the requested two-line asymmetry report. Three blank lines must
  separate it from the terminal heading. Match the job, triggering card,
  frequency, warning count, order and one-based steps exactly. Steps must
  strictly increase within the floating-terminal solve. Unreported steps
  are possible because only small pivots produce warnings.
* Each 28-column line must use the historical `I3` and `1P,E16.8`
  formats, including the same signed two-digit exponent. Accept only
  finite, nonnegative squared magnitudes below `1e-10`. A warning outside
  this network position fails the reader. Quoted text on CM or CE remains
  literal.
* For the squared magnitude alone, allow an absolute difference of one
  printed increment, `10^(k−8)` for reference exponent `k`. For example,
  the limit for `6.90585522E-11` is `1e-19`. Subtract the printed values
  in decimal to keep the boundary exact. Both fields per row count toward
  the printed total. Every changed magnitude counts as a changed field,
  including a difference within the limit. The observable is
  `network_pivot`.

The extended reader accepted all 12 complete synthetic comparisons, including
both asymmetry controls. Replaying the 51-frequency example in the candidate
against the same archived originals also passed in both dialects. Each
comparison counted 464,193 fields, including 36 from the 18 warning rows.
The fixed-column run had 2,482 changed fields and exact warnings. The
free-field run had 2,496 changed fields, including the one warning at
48.8 MHz exactly at its limit. Only the free-field result depended on
treating the magnitude as a numerical diagnostic.
