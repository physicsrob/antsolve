# Can an optimizer trust the derivative?

**PyTorch differentiated each tested model accurately. Changing the cuts could still change the design direction or step size an optimizer would choose.** The most promising dipole calculation combined smooth currents with zero tip current, an averaged cylindrical kernel and short intervals near the ends. On the doublet, integrated testing substantially reduced the sensitivity of the arm-length derivative to mesh changes. We have no independent physical derivative for that geometry.

## Two separate checks

1. In [sensitivity.py](sensitivity.py), change the physical length while keeping the mesh fractions, source width, radius, frequency and voltage fixed. Differentiate resistance and reactance through the PyTorch assembly and solve. Compare with centered differences at ±0.01% and ±0.005% of the length. Across [74 derivatives](evidence/sensitivity.csv), the largest relative disagreement in the complex slope was $2.16\times 10^{-6}$ at the smaller step, rounded up. The corresponding maximum over the individual components was below $2.24\times 10^{-6}$.
2. Repeat with different meshes. On the dipole, also vary length in the [independent spectral calculation](reference.md). It uses no spatial mesh. This checks the sensitivity of the numerical model, including the gradient that would steer a search.

The independent calculation adjusts normalized radius and drive width as length changes. Its [finite differences](evidence/length_reference.csv) at 1024 modes and ±25 µm provide the comparison values below. Halving the step moved the complex derivative by less than 0.014 Ω/m at both frequencies. Increasing from 512 to 1024 modes moved it by 0.0025 Ω/m at 299.792458 MHz and 0.90 Ω/m at 550 MHz, rounded up. These changes estimate numerical sensitivity of the reference.

## Straight dipole

Derivatives with respect to **total tip-to-tip length** at 0.5 m, in Ω/m. The two reduced-kernel cases use 24 passive segments per arm and three across the drive, uniform on each span. Both cylindrical cases use 64 per arm, six across the drive and quadratic grading toward the tips. This table shows two practical resolutions. The [matched comparisons](rims.md) separate the changes.

| MHz | Solve | dR/dL | dX/dL | Relative complex slope error | Relative dR/dL error |
| ---: | --- | ---: | ---: | ---: | ---: |
| 299.792458 | Spectral reference | 545.57 | 1903.09 | | |
| | Reduced, center | 528.16 | 1871.07 | 1.84% | 3.19% |
| | Reduced, Galerkin | 545.99 | 1901.66 | 0.075% | 0.077% |
| | Cylinder, linear | 545.05 | 1902.82 | 0.030% | 0.095% |
| | Cylinder, sinusoidal | 545.49 | 1903.05 | 0.0049% | 0.016% |
| 550 | Spectral reference | 3405.02 | −25904.03 | | |
| | Reduced, center | 2927.74 | −25553.90 | 2.27% | 14.02% |
| | Reduced, Galerkin | 3162.94 | −25927.19 | 0.93% | 7.11% |
| | Cylinder, linear | 3578.43 | −25872.19 | 0.67% | 5.09% |
| | Cylinder, sinusoidal | 3432.07 | −25897.80 | 0.11% | 0.79% |

Near antiresonance the reactance slope dominates the norm. **Use the error in the actual optimization objective.** A 0.67% complex error here includes a 5.09% error in the slope of resistance. A search for a resistive match would care about that component.

## Doublet

Vary the common length of **both arms** about 10 m while the 5 cm feeder, both antenna joints and the 1 V drive stay fixed. All methods read the same work port. The derivatives are in Ω/m.

| Segments | Center | Galerkin, same NEC basis | Galerkin, linear current |
| ---: | ---: | ---: | ---: |
| 25 | −104.06 + j470.69 | −372.99 + j763.81 | −410.07 + j805.45 |
| 49 | −143.37 + j531.60 | −370.02 + j762.27 | −381.70 + j775.51 |
| 97 | −201.30 + j606.50 | −368.63 + j761.22 | −374.32 + j767.48 |
| Change, 25 to 97 | 26.14% | 0.60% | 5.77% |

The percent uses the larger magnitude as denominator. These meshes test the same reduced equation in free space. The smaller spread is encouraging. The [local flux](flux.md) still shows power discrepancies, so we cannot tell an optimizer which slope is physically correct.

## Cost of the experimental solves

Median elapsed milliseconds on one Intel Core Ultra 5 125H CPU thread, PyTorch 2.13.0+cpu, double precision. The [timing script](checks.py) rotates order, drops one warm-up per method and takes seven trials. Timing includes basis formation, interaction matrix, right-hand side, solve and current recovery on an existing plan and geometry. It excludes imports, geometry construction, far fields, diagnostics and backpropagation. See [minima, medians and maxima](evidence/cost.csv). Results vary with processor state.

| Case | Segments | Historical | Accurate center | Same-basis Galerkin | Linear reduced |
| --- | ---: | ---: | ---: | ---: | ---: |
| Uniform dipole 24/3 | 51 | 5.9 | 2.1 | 42.0 | 32.8 |
| Uniform dipole 64/6 | 134 | 17.4 | 10.5 | 257.6 | 60.8 |
| 5 cm doublet | 25 | 12.3 | 1.3 | 28.9 | 99.8 |
| 5 cm doublet | 97 | 30.9 | 5.6 | 294.6 | 268.1 |

On the tip-graded dipole, the cylindrical solve took **24.9 and 119.8 ms** for linear currents at 24/3 and 64/6, and **30.2 and 151.9 ms** for sinusoidal currents. The cylinder uses a specialized parallel-axis integral. The same-basis Galerkin control integrates on general wire segments. These are experimental assembly costs at fixed counts. They do not establish time to equal physical accuracy or the cost of a general bent-wire implementation.

For an optimization experiment, keep the cuts fixed during a step. Recheck accepted designs on separate cuts, including the objective and the gradient components that affected the step. The [mesh selection study](../meshing/README.md) explains why successive changes on one sequence can miss a problem.
