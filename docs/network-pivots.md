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
The [shared elimination routine](../necneo/kernels/factr.py) selects the
last row attaining the largest squared modulus at each step. The reported
integer is the one-based step. The value uses eight decimal places in
exponential notation.

`result.solution.network_pivots` contains the unrounded warning pairs.
The [network solver](../necneo/networks.py) computes them from a detached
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
Setting `NECNEO_NATIVE=.build` also runs the two pinned native programs on
the six synthetic controls in temporary directories.
