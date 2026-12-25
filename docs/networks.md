# NEC-2 networks

`antsolve.networks.solve_network` uses the loaded structure and the active NT and TL cards. The backend supplies the structure's `solve(rhs)` operation. A change of source, line parameter or circuit topology can reuse the structural LU factors. A diagnostic caller with a dense matrix can pass `factors=torch.linalg.lu_factor(matrix)` from that assembly.

## Electrical conventions

Enter two (tag, ordinal) pairs on `NT` and `TL`. A zero tag selects
an absolute segment number. With two 21-segment wires tagged 1 and 2,
`TL 1 11 2 11 50 0` connects segments 11 and 32 through a 50 Ω line.
The two resolved segments must be distinct. Numbering starts at one.
Every segment appearing on multiple cards is one electrical node. The
solver uses the following conventions from the 1981 listing.

* NT gives the three complex short-circuit admittances Y11, Y12 and Y22.
  The off-diagonal entries are equal.
* TL uses metres for length. A nonpositive length selects the separation
  between segment centres. Electrical phase uses the profile's `two_pi`
  and the wire geometry's wavelength. For positive characteristic impedance
  Z, the mutual entry is `j / (Z sin(phase))`. Each diagonal starts with
  `-cos(phase)` times that entry, then adds its local shunt admittance.
  Negative impedance marks a crossed line and reverses only the mutual
  entry. The declaration table shows the magnitude of Z and the line type.

Solving unit gap excitations in one call gives the wire admittance matrix
at the distinct source and network nodes. Add the two-port admittances to
obtain Y. Driven nodes D have prescribed voltages. At floating nodes F,
solve `Y_FF V_F = -Y_FD V_D`. The same voltages combine the three wire
current coefficients A, B and C for field projection.

The wire centre current is A + C. A source at a network node also supplies
the network branch current. Source power and gain normalization use the
full source current. Network loss is half the real part of the voltage
inner product with the network branch currents. An individual wire
connection can have negative real power. The network declarations are
grouped by card kind in first appearance order. Connection rows list
floating nodes followed by driven nodes, preserving the original encounter
order within each group. Source rows preserve EX order.

## Evidence and limits

Run `python -m unittest tests.test_network_adapter` with the project's
PyTorch interpreter. The tests exercise both deck spellings for all six
[network fixtures](../tests/fixtures/networks), including the crossed 11-line
array in manual example 5. They check impedance, terminal voltage and
current, power balance, Kirchhoff residual, field amplitude and phase.
They also exercise a 225–325 MHz sweep, mixed NT/TL cards, multiple drives,
an impedance load on a floating segment, LU reuse, replacement and cancellation.

The fixed decks were checked against the recovered January 1981 Fortran
listing. [The archived runs](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/historical/results.csv) identify
the decks and native output hashes. In a separate comparison of those six
reports, all 22 network connection rows and all 288 complex wire currents
agreed at their displayed precision. This checks circuit compatibility.
It does not validate the underlying wire approximation against measurements.

The adapter requires distinct voltage sources. A line within `1e-10` of an
integer number of half wavelengths raises `ArithmeticError` because this
admittance representation is singular there. Floating blocks with condition
number above `1e12` or near-complete admittance cancellation are rejected.
The relative norm of the current remaining at floating nodes must be at most
`1e-10` of the source current norm.

## Small network pivots

Both NEC-2 programs print a `PIVOT` warning when the **squared magnitude**
of an elimination pivot falls below `1e-10`. In the network section this
concerns only terminals without prescribed voltages. A warning can occur
even for one floating terminal with a perfectly well-conditioned scalar
equation.

Let `Y` be the wire plus circuit admittance, `F` the floating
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

See [the pivot controls](../tests/test_network_pivots.py) for an
example with a single floating terminal.

## Driving-point admittance asymmetry

The fourth integer in `EX 0 1 3 10 1.` asks NETWK to report the largest
relative asymmetry and its root mean square. On an ordinary voltage-driven
wire network the last EX card selects this option. Read
`result.solution.asymmetry` after `simulate`, or pass `asymmetry=True`
to [solve_network](../antsolve/networks.py). The returned `Asymmetry` has
one-based absolute segments `first` and `second` plus dimensionless
`maximum` and `rms`. With the option disabled the field is `None`.

Use the original structure admittance including any segment loads, before
adding the NT and TL contributions. Its columns are already available from
the unit-voltage solves. The historical unit-field solve divides each
column by the driven segment length. The two conventions differ by one
common sign, which cancels in the relative difference.

Number distinct terminals in card order, appending any remaining sources
in EX order. For each later observation i and earlier drive j, form
`abs((Y[i,j] - Y[j,i]) / Y[i,j])`. The denominator makes that ordering
significant. NETWK reports the last pair attaining the maximum and takes
the RMS over all pairs. A symmetric response yields an explicit zero.
A zero denominator raises `ArithmeticError`. The diagnostic accepts two
to thirty distinct sampled segments. It leaves the currents unchanged.

For example, both Fortran versions of guide 5 give 1.073E-02 at
segments 65 and 23 and an RMS of 5.722E-03. The
[tests](../tests/test_asymmetry.py) verify the diagnostic with separate
unit-field solves.

```sh
python -m unittest tests.test_network_adapter tests.test_network_reports tests.test_network_pivots tests.test_asymmetry
```
