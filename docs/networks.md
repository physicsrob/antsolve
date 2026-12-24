# NEC-2 networks

`antsolve.networks.solve_network` uses the loaded structure and the active NT and TL cards. The backend supplies the structure's `solve(rhs)` operation. A change of source, line parameter or circuit topology can reuse the structural LU factors. A diagnostic caller with a dense matrix can pass `factors=torch.linalg.lu_factor(matrix)` from that assembly.

## Electrical conventions

Each network names two distinct absolute segment numbers, starting at one.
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

The [independent reader](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/asymmetry_reports.py) recovers
the original card order from the control echoes and grouped declarations.
It checks both fixed-width records between the last declaration and the
connection-point heading. [Tests](../tests/test_asymmetry.py) also verify
the result with separate unit-field solves.

```sh
python -m unittest tests.test_network_adapter tests.test_network_reports tests.test_asymmetry
```

The historical check used eight authenticated listings. Both 1981 guide
example 5 and its NEC2DX counterpart report 1.073E-02 at segments 65 and 23
and an RMS of 5.722E-03. The backend matches both records exactly. The
[parallel dipole controls](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/lifetimes/README.md) use mixed
NT and TL cards, changed drives and repeated sweeps in the 1981 and
fixed-input NEC2DX builds. Their residual asymmetry is near machine
precision. The comparison uses a relative allowance of 0.002 and an
absolute floor of 1e-10. All eight full comparisons passed.
