# CP isolation data

`CP` measures maximum power transfer between wire segments by combining multiple single-source solutions. In this free-field example each of two parallel dipoles receives a different complex drive. The second `XQ` completes the table.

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
assert round(pair.db, 3) == -7.320
```

The optimum load on segment 17 is 55.5310 − j24.7681 Ω. With that load the input impedance at segment 6 is 62.9026 + j64.6927 Ω. The [report projection](../antsolve/coupling.py) prints each pair in declaration order under **ISOLATION DATA** after the final power budget.

## Supported sequence

* Declare two to five distinct segments using one or more `CP` cards, up to two tag and ordinal pairs per card. Print controls `PT` and `PQ` may separate them. The ordinal is one-based within the tag. Tag zero selects an absolute segment number. Each result includes the declared pair and the resolved absolute number.
* At one frequency, drive each target in order with a separate ordinary voltage source. The backend counts a solution when its single source matches the next target. Reusing the solution for another observation adds no drive. An incomplete sequence produces no table.
* Keep the operator fixed between those drives. This path excludes network cards, incident waves and frequency sweeps. After completion use a new CP group or cancel CP with a separate empty `CP` card before another solve. The historical routine can index past the final target on an extra solve.

Use the reported port currents and `CP` result for the default solver
or a refined mesh. These currents can differ from the current sampled
at the segment center because the port spans a finite length.

## Historical calculation

The [1981 listing](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/printed/README.md) and [NEC2DX](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/fortran/README.md) use the same COUPLE calculation. One drive fills one row of an admittance matrix in S. Each entry is the physical wire center current in A divided by the voltage of that drive in V. The native diagnostic current needs a wavelength multiplier. The backend already returns currents in A.

For a pair in CP order, average its two complex mutual admittances before squaring. The equations use $q = ((Y_{12} + Y_{21}) / 2)^2$ and $c = |q| / (2\Re(Y_{11})\Re(Y_{22}) - \Re(q))$. The dimensionless value $c$ is `pair.coefficient`.

* For $c < 0.01$ use $g = (c + c^3/4)/2$. Otherwise use $g = (1 - \sqrt{1-c^2})/c$.
* The maximum coupling in dB is $10\log_{10} g$, with the historical −999.99 dB floor for $g < 10^{-20}$.
* Set $\rho = g\overline{q}/|q|$ and $Y_L = ((1-\rho)/(1+\rho) + 1)\Re(Y_{22}) - Y_{22}$.
* The load and input impedances in Ω are $1/Y_L$ and $1/(Y_{11} - q/(Y_{22}+Y_L))$.

This implementation rejects singular pairs and coefficients outside $0 < c \leq 1$. It omits the exceptional Fortran error record and undefined zero-coupling arithmetic.

## Local checks

```sh
python -m unittest tests.test_coupling
```

### Fortran comparison

The [original replay](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/tests/test_coupling_reference.py) used both pinned Fortran builds.
For each build the replay runs seven generated free-space controls in isolated directories. They cover the pair above, weak and strong coupling, reversed targets, absolute numbering at a 2 m wavelength, and three and five targets. The test verifies the ordinary and diagnostic listings agree after timing removal. It reconstructs admittances from units 95 and 96, checks them against the backend, and compares both projections directly with the native isolation block. The [independent reader](https://github.com/physicsrob/antsolve/blob/273dcf189e8dda3618f0545bea91e3cd5b7d3844/compatibility/coupling_reports.py) also checks the table position, exact pair identities, order and fixed columns during full report comparison.

Each profile also uses the archived guide example 6 at 465.84 MHz. This case couples an axial wire and a radial wire on a cylinder. Both native listings report −13.709 dB, a load of 55.8248 − j20.6383 Ω and an input impedance of 18.2293 − j116.438 Ω. That comparison uses the archived listing alone, so its admittance difference is blank in the TSV.

All 16 full report comparisons passed. The 38 printed pair rows matched exactly across the two profiles. The largest absolute difference among unrounded admittances in the 14 generated runs was 3.044 × 10⁻¹⁴ S.
