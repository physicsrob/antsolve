# NEC-2 networks

Use `NT` for a reciprocal two-port or `TL` for a transmission line.
Enter two (tag, ordinal) pairs. Count segments from one within each
tag. Tag zero selects an absolute segment number. The two terminals
of each card must resolve to distinct segments. A segment shared by
several cards is one electrical node.

## Connect two dipoles

Here `TL 1 11 2 11 50 0` connects the centers of two 21-segment
dipoles through a 50 Ω line. The centers are segments 11 and 32.
The zero length tells Antsolve to use their separation, 0.2 m.

```python
from antsolve import simulate

result, = simulate("""CE Two dipoles connected by a transmission line
GW 1 21 0 0 -.25 0 0 .25 .001
GW 2 21 .2 0 -.25 .2 0 .25 .001
GE
FR 0 1 0 0 299.792458
TL 1 11 2 11 50 0
EX 0 1 11 0 1
XQ
EN
""").results
source, = result.solution.ports
print(source.impedance, source.current)
for terminal in result.solution.terminals:
    print(terminal.segment, terminal.current)
```

Expect **16.30 − j16.36 Ω** at the source. At segment 11 the source
supplies about **30.56 + j30.68 mA**, of which **12.69 + j1.54 mA**
flows into the conductor. The rest flows into the line.

* `ports` gives the full source current used for input impedance, power
  and gain. Source rows follow `EX` order.
* `terminals` gives the conductor current at each network node.
  Floating nodes (those without a voltage source) come first, then
  driven nodes. Each group keeps the order of first appearance. Here
  segment 32 precedes segment 11.
* `currents` samples the wire at segment centers. In compatibility mode
  on the original segments, the center current $A+C$ gives the terminal
  current. The default solver averages over the terminal span.

## Electrical conventions

Group up to 30 `NT` and `TL` cards together. `PT` and `PQ` may separate
them. A new group replaces the previous network. To cancel it, start
a new group with `NT 0 -1` or `TL 0 -1`. The listing groups declarations
by kind, starting with the first kind encountered.

| Card | F1–F2 | F3–F4 | F5–F6 |
| --- | --- | --- | --- |
| `NT` | Y11 | Y12 = Y21 | Y22 |
| `TL` | Characteristic impedance in Ω, length in metres | Shunt admittance at terminal 1 | Shunt admittance at terminal 2 |

Give each admittance as real and imaginary parts in siemens. `NT` uses
short-circuit admittances. For `TL`, any nonpositive length selects the
distance between segment centers. Use a positive impedance for a straight
line and a negative value for a crossed line. Zero is invalid.

At electrical length θ in radians and impedance magnitude Z, the straight
line's mutual admittance is `j / (Z sin θ)`. Each diagonal is `−cos θ`
times this entry plus the local shunt admittance. Crossing the line
reverses only the mutual entry.

## Floating terminals and limits

The [network solver](../antsolve/networks.py) adds the circuit and
antenna admittances to obtain `Y`. Driven nodes `D` have prescribed
voltages. For floating nodes `F` it solves `Y_FF V_F = −Y_FD V_D` so
the external current vanishes. Network loss is half the real part of
the voltage inner product with the network branch currents. A single
conductor connection can have negative real power.

Use distinct voltage sources. Antsolve raises `ArithmeticError` when
the line length in half wavelengths differs from an integer by less
than `1e-10`. The admittance representation is singular at integer
values. Antsolve also rejects floating blocks with condition number
above `1e12` or near-complete admittance cancellation. The relative
current residual `result.solution.kcl_error` must be at most `1e-10`.

## Small network pivots

A `PIVOT` warning concerns the floating terminals. It can appear even
for one well-conditioned scalar equation. Each entry of
`result.solution.network_pivots` gives a one-based elimination step
and the squared pivot magnitude, reported when it falls below `1e-10`.

NEC-2 scales the floating equations by segment lengths `s` in
wavelengths. In order of first appearance, the matrix for the
[elimination](../antsolve/kernels/factr.py) is `-Y[F,F] @ diag(s)`.
The last row with the largest squared magnitude wins a tie. Antsolve
computes warnings on a detached copy of this block. The voltage solve,
its derivatives and the conditioning checks use the physical admittance
matrix.

## Driving-point admittance asymmetry

Change the dipole example's source to `EX 0 1 11 10 1` to check
reciprocity. The fourth integer on the last `EX 0` selects this
diagnostic. Read `result.solution.asymmetry` for the maximum and root
mean square relative differences (`maximum` and `rms`) and the pair of
absolute segment numbers at the maximum. Here the only pair has
`first=32` and `second=11`. Disabling the option gives `None`.
The diagnostic leaves the currents unchanged.

Use the antenna admittance `Y` including loads, before adding `NT`
and `TL` contributions. Number distinct terminals in card order,
appending any remaining sources in `EX` order. For each later
observation i and earlier drive j, form
`abs((Y[i,j] - Y[j,i]) / Y[i,j])`. The denominator makes that order
significant. A zero denominator raises `ArithmeticError`. NEC-2 reports
the last pair attaining the maximum and takes the RMS over all pairs.
The diagnostic accepts two to thirty distinct sampled segments.
