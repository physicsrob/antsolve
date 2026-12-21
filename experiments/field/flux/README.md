# Can the far field resolve a tiny dielectric load?

The [gap reference](../../assembly/feed/README.md) has a 4 mm lossy collar straddling the feed of a 500 mm dipole. At 285 MHz and 1 V peak, its broadside far coefficient is about 0.82 V. Fitting the collar changes the complex coefficient by just **25.75 µV**. Subtract two level 1 solutions with separately generated meshes and the change differs from the independent surface calculation by 2.91%. Keep the collar dimensions and substitute air in the unloaded calculation and this drops to **0.0047%**.

| Relative discrepancy in the collar signal | Level 1 | Level 2 | Level 3 |
| --- | ---: | ---: | ---: |
| Generate each mesh separately | 2.91% | 0.74% | 1.29% |
| [Keep the same mesh](matched.csv) | 0.0047% | 0.0013% | 0.0112% |

The common grid also keeps the radiation integration cylinder and absorbing layer fixed. Use it for small material changes. Refinement alone gave a nonmonotone result. These figures compare complex values at three angles including phase.

## What sets the comparison scale?

The [projection](method.md) uses only the magnetic field in vacuum. Check it on the [203.2 mm open tube](../../physics/jacket/README.md) bare, flush insulated and lossy, and the physical gap with and without its collar. The table gives maximum relative discrepancies in **parts per million**, using the [study protocol](protocol.md).

| Check | Level 1 | Level 2 | Level 3 |
| --- | ---: | ---: | ---: |
| Field vs independent spectral solution, bare tube | 28.16 | 9.44 | 3.74 |
| Field vs independent surface solutions, physical gap | 23.26 | 3.32 | 2.17 |
| Field vs physical currents from the same solve | 5.45 | 0.194 | 0.208 |
| Radiated power vs accepted power less heat | 5.37 | 0.392 | 0.023 |
| Radiated power vs direct flux through three cylinders | 1480 | 550 | 279 |

Refining the [independent surface calculation](references.csv) from 208 to [318 panels](fine.csv) changes its fields by 4.09 ppm and the small collar signal by 5.32 ppm. Agreement at these scales gives a numerical comparison. The physical feed remains an idealized uniform source.

At level 3, dropping the direct gap current from the [current transform](field3.csv) shifts the bare field by 0.696%. Omitting dielectric polarization in the lossy jacket shifts it by 0.032%. Doubling the angular order from 16 to 32 changes [integrated power](power3.csv) by less than one part in $10^{14}$.

The [material derivatives](slopes.csv) of field and power agree with centred perturbations within 0.035% and 0.0024% respectively. Vary the real permittivity by $\pm 0.001$ at fixed loss on level 1. The three starting materials include a transparent jacket, where the derivative is nonzero.

## Reproduce

The first two commands need the installed dependencies and the standard library respectively. Regenerating the CSV files also needs SciPy. Run from a checkout.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest tests.axial.test_flux
python -B -S -m experiments.field.flux.check
python -m experiments.field.flux.references nominal
python -m experiments.field.flux.references fine
python -m experiments.field.flux.study 1 2 3 matched slopes
python -B -S -m experiments.field.flux.check
~~~
