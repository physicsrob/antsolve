# Choose the cuts with the mast in place

For the [three-element Yagi](installations.md#a-three-element-yagi-on-a-mast)
with the separated mast at **x = +70 mm** and the top **100 mm above the
boom**, use **349, 320 and 294 mm** for the reflector, driven element
and director. Trim 11, 20 and 16 mm respectively from the stock lengths,
half at each end. Keep the rod centers and 14 mm feed band fixed.

The goal here is to hear a station at 0° over one at 135° across
432–438 MHz. Measure horizontal azimuth from +x, toward the director,
increasing toward +y. Maximize the smallest difference in realized gains.
Require at least 6.5 dBi toward the wanted station and at most 2:1 SWR
relative to 50 Ω. All results are predictions for the specified metal
in free space.

## Which installation?

The two finalists differ by 4 mm on the reflector. If either separated
mast position must work, use **345, 320 and 294 mm**. Of these two
choices, the shorter reflector also wins on the welded tee at +70 mm.

| Mast at x = +70 mm | 345 / 320 / 294 mm | 349 / 320 / 294 mm |
| --- | ---: | ---: |
| Separated mast, 14 mm clear of the boom | 20.12 dB | **21.94 dB** |
| [Welded tee](installations.md#what-if-the-mast-is-welded-to-the-boom) | **20.56 dB** | 18.81 dB |

Each entry is the **minimum rejection** over the same 36 frequency
and cutting-error combinations. Both cuts met the gain and match limits
in both drawings. If either drawing is possible and the position is
fixed, the shorter reflector gives the better worst case. Rechecking
the limiting welded builds with finer rod, tee and integration settings
preserved its advantage of over 1.7 dB. The tee changes diameter, position
and height as well as the current path. Neither drawing includes a clamp.

## Run a single build

From the source directory with Antsolve installed and a C++17 compiler,
check the worst match for the recommended separated build. A minus
means 1 mm shorter **tip to tip**, in reflector, driven, director order.
This job solves 348, 321 and 295 mm rods at 438 MHz.

```sh
python examples/verify_installed.py --refine --case margin/mast_plus_70/438000000/-++
```

For different lengths, height or frequency, edit the inputs directly.

```python
from examples.installed_beam import beam, solve, pattern

port, parts = beam(boom=True, mast_x_mm=70, mast_top_mm=100,
                   lengths_mm=(349, 320, 294), level=2, m=2)
state = solve(port, parts, frequency_hz=435e6, order=10, mutual_order=7)
result = pattern(state)
print(result["gain_0_dbi"] - result["gain_135_dbi"], result["swr"])
```

## How the search works

The [search](../examples/optimize_installed.py) tries all 48 combinations
of four reflector lengths, three driven lengths and four director lengths.
It also solves the stock drawing. Each goes through three configurations
at 432, 435 and 438 MHz. The first has only the rods. The other two have
a metal boom plus the separated mast at −70 or +70 mm.

| What the builder knows | Selected lengths, mm | Minimum rejection in that search | Maximum SWR |
| --- | --- | ---: | ---: |
| Rods only | 345 / 320 / 294 | 23.14 dB | 1.41 |
| Can choose the mast position | 349 / 320 / 298 at +70 | 26.01 dB | 1.88 |
| Must work at either position | 345 / 320 / 298 | 18.03 dB | 1.96 |

The rows have different requirements. For a fair comparison, put the
designs on the same support and test them again.

### Why change the winning cuts?

The [verification](../examples/verify_installed.py) uses 432, 433.5,
436.5 and 438 MHz. The two middle frequencies are new. At each frequency,
check the nominal lengths and all eight combinations of ±1 mm errors.
Do this on both separated mounts. Stock is a nominal control only.

| Build at +70 mm | Minimum rejection | Minimum wanted gain | Maximum SWR |
| --- | ---: | ---: | ---: |
| Stock | 12.42 dB | 5.37 dBi | 6.271 |
| 345 / 320 / 294 mm, rods only in search | 20.12 dB | 7.37 dBi | 1.894 |
| 349 / 320 / 298 mm, chosen hole | 24.70 dB | 7.45 dBi | 1.995 |
| 345 / 320 / 298 mm, either hole | 22.03 dB | 7.53 dBi | 2.077 |
| **349 / 320 / 294 mm**, with matching margin | 21.94 dB | 7.29 dBi | **1.823** |

At 438 MHz with errors `-++` the 298 mm director on the mast-optimized
build gives 1.995 SWR at axial level 2. Levels 3, 4 and 5 give **2.012,
2.022 and 2.029**. It fails the design limit. The choice for either
hole fails already at level 2.

We then tightened the **nominal search** to 1.8:1 SWR and left the
acceptance limit at 2:1. This produced the 349 / 320 / 294 mm cut list
for +70 mm. If the mount can be in either position, the tighter screen
returns the rods-only cut list. The tighter screen is a design choice
made after seeing the first failures.

### New frequencies, errors and meshes

We checked both finalists at axial level 3, every 0.5 MHz from 432
through 438, with all 27 combinations of −1, 0 and +1 mm errors.
All **351 cases per row** below met the two limits. These samples
include some earlier combinations. They do not bound the response
between samples.

| Lengths, mm | Mast x | Minimum rejection | Minimum gain | Maximum SWR |
| --- | ---: | ---: | ---: | ---: |
| 349 / 320 / 294 | +70 mm | **22.09 dB** | 7.29 dBi | 1.836 |
| 345 / 320 / 294 | +70 mm | 20.30 dB | 7.38 dBi | 1.907 |
| 345 / 320 / 294 | −70 mm | 16.15 dB | 7.23 dBi | 1.829 |

For the first row the worst rejection occurs at 432 MHz with `-+-`,
the lowest wanted gain at 432 MHz with `+--` and the worst SWR at
438 MHz with `-++`. Varying axial level through 5, azimuthal order
from 1 to 3 and integration orders from 8/6 to 12/9 on the limiting
builds kept SWR below 1.86. Moving the mast top to 80 or 120 mm
preserved the preference on the three nominal search frequencies.

**Rejection at 135° leaves other directions exposed.** On the four-frequency
error grid at level 3 the strongest gain over 90° to 270° for the
349 / 320 / 294 mm build was
−1.54 dBi at the 270° edge, with `++-` at 432 MHz. To suppress the whole
rear sector, use a [different objective](yagi.md).

## Reproduce the search and checks

These commands run 441 and 296 solves respectively. Allow time for a
batch. With no `--refine` the mesh is for exploration. The frozen cut
list is checked against the refined search.

```sh
python examples/optimize_installed.py --refine > search.json
python examples/verify_installed.py --refine --training-selection search.json > checks.json
```

Both programs have `--cases`, `--case` and `--replay`. The search takes a
zero-based index. Verification takes the name in the case list. Collect
individual readings in a JSON array for replay. It checks coverage,
duplicates and mesh consistency. The whole-run JSON also works.

To reproduce the SWR failure of the original 298 mm director, vary
only the number of axial panels.

```python
from examples.verify_installed import holdout_cases, evaluate_case

jobs = {case["name"]: case for case in holdout_cases()}
case = jobs["mounted/mast_plus_70/438000000/-++"]
for level in (2, 3, 4, 5):
    row = evaluate_case(case, level=level, m=2, order=10, mutual_order=7)
    print(level, row["swr"])
```

To reproduce the denser grid use `optimize_installed.evaluate_case`
with `level=3, m=2, order=10, mutual_order=7`. Supply a dictionary with
`lengths_mm` after errors, `mast_x_mm` and `frequency_hz`. For the welded
comparison, use the 36 `holdout_cases()` entries per cut at +70 mm
from `verify_installed`. Replace the builder in the single-build example
with `port, parts, tee = bonded_mount.beam(70, lengths_mm=lengths,
level=2, m=2, around=12, axial=2)` from `examples.bonded_mount`. Keep
the same frequency, integration orders and gain calculation.

## Where gradients help

The rod choices above use whole-millimeter alternatives on actual
surfaces. The surface solver supports a direct derivative for a rigid
mast translation. It keeps all panels, currents and coupling terms in
the calculation.

```python
from examples.installed_beam import mast_sensitivity

db, db_per_mm = mast_sensitivity(70, lengths_mm=(349, 320, 294),
                                 level=2, m=2, order=10, mutual_order=7)
print(db, db_per_mm)
```

At 435 MHz the slope is +0.10485 dB/mm. Rebuilding at ±0.05 mm about
the same x gives +0.10485 dB/mm by a centered difference. Moving the
mast by a full millimeter changes rejection by +0.10167 dB.

## A larger beam

[This example](../examples/yagi_mast.py) compares Martin Steyer’s
[DK7ZB dimensions and the rounded redesign](yagi.md#cut-list) with and
without a hypothetical metal boom and mast. The original design uses
PVC. Here the driven tube is continuous across a 12 mm voltage band.
The isolated boom runs from x = −10 to 2990 mm, the mast is at
x = 1500 mm, and their radii, spacing and mast ends match the separated
drawing above.

```sh
python examples/yagi_mast.py --refine
```

| 14 elements, 430 / 435 / 440 MHz | Minimum front to strongest rear | Minimum forward gain | Maximum SWR |
| --- | ---: | ---: | ---: |
| Original rods | 20.79 dB | 16.22 dBi | 1.46 |
| Redesigned rods | 27.95 dB | 16.18 dBi | 1.36 |
| Original with supports | 18.72 dB | 15.82 dBi | 1.26 |
| Redesign with supports | **22.13 dB** | 15.83 dBi | 1.54 |

The support reduces the advantage on the sampled frequencies. A separate
0.1° scan agreed with the refined rear peak within 0.001 dB. The
[41-frequency wire benchmark](yagi.md) uses a split feed and a different
current model. Neither comparison measures a built antenna.
