# CP isolation data

`CP` reports the maximum power transfer between wire segments and the
load that achieves it. Drive each target separately in declaration order.
Here the second `XQ` completes the table for two parallel dipoles.

```python
from antsolve.compat import simulate

run = simulate("""CM Two parallel dipoles
CE
GW 1 11 0.0 0.0 -0.25 0.0 0.0 0.25 0.001
GW 2 11 0.2 0.0 -0.24 0.2 0.0 0.24 0.001
GE 0
FR 0 1 0 0 299.8 0.0
CP 1 6 2 6
EX 0 1 6 0 1.0 0.25
XQ 0
EX 0 2 6 0 -0.4 0.75
XQ 0
EN
""")
assert run.results[0].coupling == ()
(pair,) = run.results[1].coupling
assert pair.first == (1, 6, 6) and pair.second == (2, 6, 17)
print(pair.db, pair.load_impedance, pair.input_impedance)
```

The maximum coupling is **−7.320 dB**. With the optimum load of
55.5310 − j24.7681 Ω on segment 17, the input impedance at segment 6
is 62.9026 + j64.6927 Ω. The listing prints each pair in declaration
order under **ISOLATION DATA** after the final power budget.

## Supported sequence

1. Declare two to five distinct segments on one or more `CP` cards.
   Each card takes up to two (tag, ordinal) pairs. The ordinal counts
   from one within the tag. Tag zero selects an absolute segment number.
   Each result adds the absolute number to the declared pair. Print
   controls `PT` and `PQ` may separate the cards.
2. Use one [ordinary voltage source](excitation-fields.md) per drive.
   The single source must match the next target to count. Another
   observation of the same solution adds no drive. An incomplete
   sequence produces no table.
3. Keep the structure, loads, ground and frequency fixed. Leave out
   networks and incident waves. After completion start a new `CP` group
   or cancel with a separate empty `CP` card before another solve.

Use the reported port currents and `CP` result for the default solver
or a refined mesh. These currents can differ from the current sampled
at the segment center because the port spans a finite length.

## Historical calculation

In compatibility mode on the original segments, each drive supplies
one row of the
[admittance matrix](../antsolve/coupling.py) in siemens. Divide the
current at each target segment's center in amperes by the complex
voltage of that drive in volts. Both axes use `CP` order.

Average a pair's two complex mutual admittances before squaring.
Write $q = ((Y_{12} + Y_{21}) / 2)^2$ and
$c = |q| / (2\Re(Y_{11})\Re(Y_{22}) - \Re(q))$.
The dimensionless value $c$ is `pair.coefficient`.

* For $c < 0.01$ use $g = (c + c^3/4)/2$. Otherwise use $g = (1 - \sqrt{1-c^2})/c$.
* The maximum coupling in dB is $10\log_{10} g$, with the historical −999.99 dB floor for $g < 10^{-20}$.
* Set $\rho = g\overline{q}/|q|$ and $Y_L = ((1-\rho)/(1+\rho) + 1)\Re(Y_{22}) - Y_{22}$.
* The load and input impedances in Ω are $1/Y_L$ and $1/(Y_{11} - q/(Y_{22}+Y_L))$.

Antsolve rejects singular pairs and coefficients outside
$0 < c \leq 1$.
