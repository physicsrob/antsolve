# Checking a Yagi under construction errors

The [cut lists and conclusions](../../docs/tolerances.md) use a prescribed error distribution. An antenna yield estimate depends on both the specifications and a model for fabrication errors. See [a published study of yield optimization for circularly polarized antennas](https://ietresearch.onlinelibrary.wiley.com/doi/10.1049/iet-map.2018.5343) for an example. Here the [search](../../examples/yagi_tolerances.py) differentiates the average loss of actual wire solves. We count passes independently in Fortran.

## Reproduce the study

Use the full research checkout and the [local Fortran build](../../compatibility/fortran/README.md). Run these commands from the root. The two default cut lists need only the installed library and examples.

```sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python examples/yagi_tolerances.py --optimize nominal
python examples/yagi_tolerances.py --optimize robust
python -m experiments.design.yagi_builds --workers 4 --initial > initial.csv
python -m experiments.design.yagi_builds --workers 4 > builds.csv
python -m experiments.design.yagi_builds --workers 4 --swr > swr.csv
python -m experiments.design.yagi_builds --workers 4 --controls > controls.csv
python -m experiments.design.yagi_builds --workers 4 --segments 19 > mesh19.csv
python -m experiments.design.yagi_builds --workers 4 --segments 27 > mesh27.csv
python -m experiments.design.yagi_builds --workers 4 --margin > margin.csv
```

The [driver](yagi_builds.py) writes CSV to standard output. Use `--build PATH` for a different reference directory. The [deck generator](yagi_checks.py) moves the three feed wires together. A driven length error moves the outer tips by equal and opposite amounts. All elements stay centred. We check the input bytes actually executed, the absence of diagnostics, and every frequency and angle before extracting the measurements.

The rear sector runs from 90° through 270°. Mirror symmetry lets the build runs stop at 180°. Printed gains have two decimal places, so we subtract them to the nearest hundredth of a decibel to retain exact ties at 25 dB. We compute realized gain and SWR from printed forward gain and complex impedance, apply the limits before formatting and retain nine decimals in the raw files to allow reclassification. The [input tests](../../tests/test_yagi_builds.py) reconstruct the 26 dimensions from the generated GW cards.

## Which results influenced the design?

* **Initial exploration.** The [first 128 draws](evidence/yagi_initial.csv) use the original 32 from [the earlier study](evidence/yagi_checks.csv) and 96 more, from NumPy generators seeded with 20261218 and 20261219 respectively. We used 11 frequencies, 1 MHz apart. Of 128 builds, 90 passed with ±1 mm throughout. Holding the reflector and driven lengths to ±0.5 mm gave 91 passes. Holding directors 1 and 2 to ±0.5 mm gave 113, gaining 24 and losing one. The SWR failure counts were 26, 26 and 5.
* **Pilot.** We explored training on perturbed versions of just the two most sensitive dimensions, directions suggested by local gradients and complete error vectors with their negatives. We also varied the loss weights and mesh. A separate 32-draw sample (seed 519) helped select the settings. Two fits passed 30 builds each. We took the one with higher nominal rear rejection and whole-millimetre driven arms. Its five vectors and their negatives come from seed 306. The nominal control uses the same objective, bounds, starting point, optimizer and mesh with just the zero error vector. The robust search uses eleven solves per trial. We compare the resulting geometries at a common level of construction error.
* **Main check.** We froze the rounded dimensions and used 256 [fresh draws](../../benchmarks/results/yagi_builds.csv) from seed 20261220. All five plans receive the same signed errors for a given row, scaled to each tolerance. We evaluated all 41 frequencies on 23 segments per element in NEC2DX. Only the chosen dimensions and error bounds differ. The [three-frequency replay](../../benchmarks/results/yagi_swr.csv) supplies the SWR variance check.
* **Diagnostics.** The [control runs](evidence/yagi_controls.csv) include a shared 1 mm cutting bias, a run of the earlier Galerkin preview and nominal results on several meshes. The [19-segment](evidence/yagi_mesh19.csv) and [27-segment](evidence/yagi_mesh27.csv) sweeps repeat the first 32 main draws. These are sensitivity checks on a subset of the 256 builds.

## Can extra gain margin help?

Going from 21 to 27 segments on the robust design reduced minimum realized gain from 16.24 to 16.05 dBi in the 11-frequency check. We raised the gain penalty threshold in the optimizer from 16.25 to 16.45 dBi for one further fit. The acceptance threshold stays at 16 dBi. Reproduce the new cut list from the root with the same environment as above.

```python
import torch
from examples.yagi_tolerances import HIGHER_GAIN, optimize

torch.set_num_threads(1)
mm = optimize(robust=True, gain_target=16.45)
print(mm.tolist())
assert mm.tolist() == HIGHER_GAIN.tolist()
```

The [follow-up](evidence/yagi_margin.csv) uses seed 20261221. Each of 32 fresh sets of errors is applied to four plans on all three meshes at all 41 frequencies. Draw 0 supplies the nominal checks and is excluded from counts. A pass across meshes requires that the same build meet every limit at 19, 23 and 27 segments per element.

| Plan | 19 segments | 23 segments | 27 segments | All three |
| --- | ---: | ---: | ---: | ---: |
| Redesign | 21 | 24 | 23 | 18 |
| Two tighter director lengths | 28 | 28 | 28 | 26 |
| Refit with errors | 31 | 31 | 24 | 24 |
| [Extra gain margin](../../examples/yagi-margin.nec) | 30 | 30 | 30 | 30 |

Requiring the same build to pass all three meshes matters. The tighter cuts passed 28 builds per mesh, yet only 26 builds passed on all three. The added gain margin traded two passes for eight recoveries relative to the first robust design. It eliminated the seven gain failures. Its remaining two failures were rear rejection misses. The smallest realized gain among its 32 builds across the three meshes was 16.10 dBi. Both designs used ±1 mm on all 26 dimensions.

Run `python examples/yagi_tolerances.py --margin` to print the follow-up cut list or `python examples/yagi_tolerances.py --optimize margin` to repeat that fit. Only the follow-up used the 16.45 dBi threshold in the construction study. The [main 256-build results](../../benchmarks/results/yagi_builds.csv) remain a separate comparison.
