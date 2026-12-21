# When the two jackets nearly touch

Place two metal tubes, each 1 mm in radius with a 1.5 mm jacket radius,
3.1 mm apart on centre. Only 0.1 mm of air remains. Put opposite charges
on the two conductors and let the charge redistribute around each one.
How well does a long section predict the differential half voltage of
infinite cylinders?

Use a unit of charge per metre of $2π ε_0$. On each cylinder the mean
charge is fixed. The higher harmonics minimize the electrostatic energy.
With $G$ the reduced two-metal charge Gram and $q$ the vector of charge
coefficients in these units, the half voltage is $π q^T G q/L$. The
[calculation](study.py) uses one panel of length $L$ on each cylinder,
with the two meridional mean slopes zero by symmetry. The
[reference](../../physics/jacket/pair.py) matches potential and normal
displacement at both dielectric surfaces with 128 angular harmonics.

| Relative permittivity | Length | Highest harmonic | Coupled | Independent jackets | Infinite reference |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 2.3 | 10 m | 1 | 0.701599 | 0.744690 | 0.657564 |
| 2.3 | 10 m | 4 | 0.658643 | 0.728270 | 0.657564 |
| 2.3 | 10 m | 9 | 0.657504 | 0.728246 | 0.657564 |
| 2.3 | 100 m | 9 | 0.657568 | 0.728314 | 0.657564 |
| 50 | 100 m | 9 | 0.284335 | indefinite | 0.283570 |

Treating the two jackets independently while retaining the bare metal
interaction overestimates the half voltage by 10.8% at 2.3. At 50 that
approximation even admits a negative electric energy for some transverse
charge distributions. The coupled model preserves positive energy.
Increasing the length reveals the angular truncation error. At high
contrast even nine harmonics leave about 0.27% error in this comparison.

This checks the static response of the jackets. The panel lengths are
deliberately extreme to approximate infinitely long cylinders. Use
shorter panels for the full antenna. With SciPy, NumPy, PyTorch and a
C++17 compiler, run `python -m experiments.sleeve.close.study`.
