# NEC-2 networks

`necneo.networks.solve_network` accepts one assembled wire matrix, including
any segment loads, and the active NT and TL cards. The wire matrix can reuse
its LU factors across changes to sources, line parameters or network topology.
Pass `factors=torch.linalg.lu_factor(matrix)` from the original assembly.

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
[network fixtures](../benchmarks/networks), including the crossed 11-line
array in manual example 5. They check impedance, terminal voltage and
current, power balance, Kirchhoff residual, field amplitude and phase.
They also exercise a 225–325 MHz sweep, mixed NT/TL cards, multiple drives,
an impedance load on a floating segment, LU reuse, replacement and cancellation.

The fixed decks were checked against the recovered January 1981 Fortran
listing. [The archived runs](../compatibility/historical/results.csv) identify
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
