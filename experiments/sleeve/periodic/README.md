# Insulation near one wavelength of wire

At the five [square loop readings](../../lab/independent/landmarks.csv)
the jacket's electrical radius $k_0 b\sqrt{|\epsilon_r|}$ reaches
0.081–0.088. This exceeds the original 0.05 limit for routed jackets.
The [wave calculation](../README.md) retains propagation between charge
sheets, but approximates the vector potential in the plastic and
projects its leading radiating moments onto the metal. How much
difference do those approximations make at the higher frequencies?

## Straight controls

Keep the 203.2 mm length, 0.3175 mm metal radius, 1.8542 mm outer radius,
$\epsilon_r=2.3$ and a 2 mm voltage span. Straighten the loop and leave
the two tips open. Now [a Maxwell solver](../../../docs/insulation.md)
can resolve the fields throughout the insulation independently. Use
the five normalized perimeters as $L/\lambda_0$ for that dipole.

[Direct comparisons](straight.csv) use 1 V peak along $+z$.
The table takes the magnitude of the complex admittance difference.
Each maximum is over the stated group of straight dipoles.

| Case | Largest difference | Relative to Maxwell | Change from 104 to 184 panels |
| --- | ---: | ---: | ---: |
| 11 [dipole readings](../../lab/eight/predictions.csv) above the old limit | 0.000317 mS | 0.0484% | 0.0028% |
| 5 square loop frequencies, 1373–1500 MHz | 0.000976 mS | 0.0430% | 0.0015% |
| 5 controls at electrical radius 0.08999 | 0.003531 mS | 0.0544% | 0.0011% |

Use the [graded meshes](../axial/routed.py) with zero angular order and
integration order 10. Compare 184 panels with Maxwell level 2, except
for the 11 readings where the archived solutions use level 1. Raising
the axial level from 1 to 2 on the other ten cases changes admittance
by at most 0.0035%. The largest disagreement in complex broadside field
is 0.0368%, in jacket heat 0.123%. The power imbalance stays below six
parts per million.

For the five [limit controls](check.py) keep the metal radius and
drive. The first uses the same 203.2 mm dipole with $2.3-j0.01$.
The others take lengths of 0.42 or 0.45 wavelengths to test the
resonant region, with radius ratios of 1.5 or 6 and relative
permittivities of $3$, $2.3-j0.01$, $1.2-j0.05$ and $1-j2.8$.
The largest admittance discrepancy belongs to the last case.

These checks support a limit of **0.09** for continuous insulation
touching the metal with $b/a\le6$ and $|\epsilon_r|\le3$. Keep **0.05**
outside that range. They sample a range of material losses and
frequencies. They give no general error bound for other drives, bends
or nearby objects. Grade the mesh near the voltage span. For the lossy
203.2 mm limit case the 51-panel default layout at order 8 differs from
level 1 by 0.67% in admittance, against 0.042% on the finer pair.

## Reproduce

The first command checks the archived comparisons using the standard
library. For new data use PyTorch, NumPy and a C++17 compiler.

~~~sh
python -S -m experiments.sleeve.periodic.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp)
python -m experiments.sleeve.periodic.study "$out"
python -S -m experiments.sleeve.periodic.check "$out"
~~~
