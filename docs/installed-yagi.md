# Choose the cuts with the mast in place

For the [three-element Yagi](installations.md#a-three-element-yagi-on-a-mast)
with the separated mast at **x = +70 mm** and the top **100 mm above the
boom**, use **348, 318 and 297 mm** for the reflector, driven element
and director. Trim 12, 22 and 13 mm in total from the 360, 340 and
310 mm stock, half at each end. Keep the rod centers and 14 mm feed
band fixed.

The goal is to hear a station at 0° over one at 135° across
432–438 MHz. Measure horizontal azimuth from +x, toward the director,
increasing toward +y. Maximize the smallest difference in realized gains.
Require at least 6.5 dBi toward the wanted station and at most 2:1 SWR
relative to 50 Ω. All results are predictions for the specified metal
in free space.

## What the new cut buys and costs

A [gradient search](#refine-the-cut-with-gradients) started from the
earlier sweep cut of 349, 320 and 294 mm and moved each rod a few
millimeters. Both cuts were then solved on one mesh at 432, 433.5, 435,
436.5 and 438 MHz, with the nominal lengths and all eight combinations
of ±1 mm errors. That is 45 solves per cut.

| Separated mast at +70 mm, top at 100 mm | Minimum rejection | Minimum wanted gain | Maximum SWR |
| --- | ---: | ---: | ---: |
| 349 / 320 / 294 mm, sweep cut, level 2 | 22.47 dB | 7.31 dBi | 1.873 |
| **348 / 318 / 297 mm**, level 2 | **24.42 dB** | 7.39 dBi | 1.950 |
| 349 / 320 / 294 mm, sweep cut, level 3 | 22.50 dB | 7.31 dBi | 1.876 |
| **348 / 318 / 297 mm**, level 3 | **24.48 dB** | 7.40 dBi | 1.948 |

The new cut adds about 2 dB to the worst sampled rejection and gives up
about 0.07 of SWR. Its worst match is at 432 MHz with the reflector and
driven element 1 mm short and the director 1 mm long. That leaves about
0.05 below the 2:1 limit, and the model has no feed line, balun or
clamp. If your feed needs more room on the match, the sweep cut is the
alternative for this mast and it costs the 2 dB.

An [earlier candidate](#why-change-the-cuts-the-search-chose) looked
acceptable at level 2 and crossed 2:1 on finer meshes, so the limiting
builds were solved again. At axial level 4 with azimuthal order 2 on
every conductor we revisited six builds from the level 3 run, the worst
one for rejection, gain and SWR on each cut. The largest change among
them was 0.03 dB in rejection, 0.0011 dBi in gain and 0.0013 in SWR.
The worst match of the new cut read 1.947.

A denser grid then covered the new cut alone on the level 3 mesh of
the table. It has 13 frequencies, every 0.5 MHz from 432 through 438,
and all 27 combinations of −1, 0 and +1 mm errors on the three rods.
All 351 cases met the two limits. The 306 cases beyond the 45 in the
table left the limiting builds and values unchanged. With a minus for
1 mm short in reflector, driven, director order, the worst cases were
24.48 dB rejection at `-+-`, 7.40 dBi wanted gain at `+--` and 1.948
SWR at `--+`, all at 432 MHz. The sweep cut has no 351-case run on this
mesh. Its denser grid used the
[sweep mesh](#new-frequencies-errors-and-meshes), so compare the two
cuts with the 45-solve rows above.

These figures describe the sampled simulated builds at a fixed 50 Ω
reference. Samples do not bound the response between them, and ±1 mm
errors do not cover every tolerance.

## Other mast positions and the welded tee

The gradient search covers the separated mast at +70 mm with its top at
100 mm and nothing else. For the other installations the earlier sweep
cuts remain the tested choices, and their tables below are the record
of how they were chosen.

If either separated mast position must work, use **345, 320 and
294 mm**. Of the two sweep cuts, this shorter reflector also does better
on the welded tee at +70 mm.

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

The sweep tables use four frequencies, 36 cases per cut and a different
end mesh from the 45-solve table above. That is why the sweep cut reads
21.94 dB here and 22.47 dB there. Compare cuts within one table.

## Refine the cut with gradients

[`trim_installed.py`](../examples/trim_installed.py) reproduces the new
cut. Run it from the source directory with Antsolve installed. It
needs a C++17 compiler.

```sh
python examples/trim_installed.py
python examples/trim_installed.py --verify 2
python examples/trim_installed.py --verify 3
```

The first command runs the search and then 27 solves per cut on the
search mesh. Those are 432, 435 and 438 MHz with the nominal lengths
and the eight ±1 mm corners. `--verify` adds the 45 solves per cut
described above at the given axial level, which takes much longer.
`--verify` alone means level 2. `--verify 3` uses the geometry and
sampling of the level 3 rows, which came from a separate calculation.
The script never runs the 351-case grid.

1. **Name the drawing.** `drawing(lengths_mm)` returns six named wires
   and the voltage source across the feed band. The names are
   `reflector`, `lower`, `upper`, `director`, `boom` and `mast`. Lengths
   are tip to tip in mm.
2. **Fix the plan.** `plan(...)` passes a segment count for each name
   to `mesh_for`. For the search it uses level 1, keeps the rods as thin
   wires and makes the boom and mast
   [round surfaces](design.md#resolve-the-current-around-a-thick-conductor)
   of azimuthal order 1. The same plan serves every trial length.
3. **Step along the slopes.** Each step recomputes rejection, wanted
   gain and SWR at 432, 435 and 438 MHz with their slopes per mm of
   each rod. The script prints the slopes once, at the sweep cut.
   Summing the absolute slopes gives a linear estimate of the worst
   ±1 mm combination at the current lengths, printed at every step.
   The search projects that estimate along the same slopes to each
   trial move and allows only moves predicted to keep at least 6.6 dBi
   and at most 1.92:1 SWR. These two margins screen predicted moves.
   The next step recomputes the slopes at the new lengths, so the
   estimate it prints can land beyond them. The run printed 1.872,
   1.908 and 1.980 SWR at its three steps. No solved score is tested
   against the margins. The search
   takes up to three steps of at most 2 mm
   per rod in 0.25 mm increments, so a rod can end up to 6 mm from the
   sweep value. A length must stay 1 mm under its blank. The result is
   rounded to whole millimeters.
4. **Check on surfaces, optional.** The linear estimate is only a
   screen. The plain command checks both cuts on the wire-rod search mesh.
   `--verify` adds a check that makes every conductor a round surface,
   with order 1 on the rods and order 2 on the boom and mast, then
   solves both cuts.

Each check prints a `Baseline` line for the sweep cut and a `Trimmed`
line for the new one. `PASS` means the 6.5 dBi and 2:1 limits held in
every solve of that line. The script exits with status `0` only if both
cuts pass every enabled check. A failed gain or SWR limit or a
nonfinite score in any of them gives status `1`, even if `Trimmed`
passes. The level 2 surface check puts the new cut at 1.950 SWR, and
the table reports 1.948 at level 3. Both are above the 1.92 screen
that the search applied to predicted moves on the coarser mesh, as is
the 1.980 estimate printed at step 3. The 2:1 and 6.5 dBi limits are
tested only on solved scores of the rounded cut, which is why the
surface check decides.

To repeat the 351 cases of the new cut, call `drawing`, `plan` and
`scores` from the script with `solve` from `antsolve.design`. Build
the plan with `level=3, hardware_order=2, rod_order=1` and solve the
13 frequencies with the 27 error combinations.

## Run a single build

To solve one build on the sweep-table mesh, edit the inputs directly.
This one is the new cut with its worst-match errors at 432 MHz. Expect
small differences from the script output because the end mesh differs.

```python
from examples.installed_beam import beam, solve, pattern

port, parts = beam(boom=True, mast_x_mm=70, mast_top_mm=100,
                   lengths_mm=(347, 317, 298), level=2, m=2)
state = solve(port, parts, frequency_hz=432e6, order=10, mutual_order=7)
result = pattern(state)
print(result["gain_0_dbi"] - result["gain_135_dbi"], result["swr"])
```

The sweep verification names its cases. A minus means 1 mm shorter
**tip to tip**, in reflector, driven, director order. This job solves
the worst match of the sweep cut, 348, 321 and 295 mm rods at 438 MHz.
It needs a C++17 compiler.

```sh
python examples/verify_installed.py --refine --case margin/mast_plus_70/438000000/-++
```

## How the sweep works

The [sweep](../examples/optimize_installed.py) tries all 48 combinations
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

### Why change the cuts the search chose?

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
| 349 / 320 / 294 mm, with matching margin | 21.94 dB | 7.29 dBi | **1.823** |

At 438 MHz with errors `-++` the 298 mm director on the mast-optimized
build gives 1.995 SWR at axial level 2. Levels 3, 4 and 5 give **2.012,
2.022 and 2.029**. It fails the design limit. The choice for either
hole fails already at level 2.

We then tightened the **nominal search** to 1.8:1 SWR and left the
acceptance limit at 2:1. This produced the 349 / 320 / 294 mm sweep cut
for +70 mm. If the mount can be in either position, the tighter screen
returns the rods-only cut list. The tighter screen is a design choice
made after seeing the first failures.

### New frequencies, errors and meshes

We checked both sweep cuts at axial level 3, every 0.5 MHz from 432
through 438, with all 27 combinations of −1, 0 and +1 mm errors.
All **351 cases per row** below met the two limits. These samples
include some earlier combinations. They do not bound the response
between samples. The new 348 / 318 / 297 mm cut passed the same 351
frequency and error combinations on a different end mesh. Its results
are [above](#what-the-new-cut-buys-and-costs) and stay out of this
table.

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
preserved the preference between the two sweep cuts on the three
nominal search frequencies.

**Rejection at 135° leaves other directions exposed.** On the four-frequency
error grid at level 3 the strongest gain over 90° to 270° for the
349 / 320 / 294 mm build was
−1.54 dBi at the 270° edge, with `++-` at 432 MHz. To suppress the whole
rear sector, use a [different objective](yagi.md).

## Reproduce the search and checks

These commands rerun the sweep and its verification with 441 and 296
solves respectively. Allow time for a batch. With no `--refine` the
mesh is for exploration. The frozen sweep cut list is checked against
the refined search.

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

To reproduce the denser sweep grid use `optimize_installed.evaluate_case`
with `level=3, m=2, order=10, mutual_order=7`. Supply a dictionary with
`lengths_mm` after errors, `mast_x_mm` and `frequency_hz`. For the welded
comparison, use the 36 `holdout_cases()` entries per cut at +70 mm
from `verify_installed`. Replace the builder in the single-build example
with `port, parts, tee = bonded_mount.beam(70, lengths_mm=lengths,
level=2, m=2, around=12, axial=2)` from `examples.bonded_mount`. Keep
the same frequency, integration orders and gain calculation.

## Where gradients help

The sweep's rod choices use whole-millimeter alternatives on actual
surfaces, and the gradient search above refines one of them. The surface
solver also supports a direct derivative for a rigid mast translation.
It keeps all panels, currents and coupling terms in the calculation.
This example uses the sweep cut.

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
