# Twelve rods with the same square screen dimensions

[Mann, Table 2.3](https://etheses.whiterose.ac.uk/id/eprint/21047/1/333712.pdf#page=100)
gives the measured resistance of a vertical rod on a square aluminium
sheet at each measured resonance. The [first comparison](README.md)
replaced Antsolve's image dipole with a rod joined to the physical
sheet. Here we also give NEC-2 and OpenNEC the **finite square**
and compare each change separately. These are the same 12 observations.

## Models

* **Infinite plane.** Each solver uses its [earlier image dipole](../expanded/rods.py).
  NEC2DX and OpenNEC use a thin wire. Antsolve uses a round conductor.
* **Finite wire grids.** NEC2DX and OpenNEC solve a rod connected
  to a 1.22 m square grid of wires in free space, with smaller cells
  at the base. The [two pitches and feed rule](wire-plan.md) were
  specified in `e810a43` before the grid runs. The base interval is
  only 1.47 to 1.55 wire radii long. The sheet wires are electrically
  short, with length to radius ratio 2π. Neither the feed junction
  nor the wire grid is an exact representation of the apparatus.
* **Finite sheet.** Antsolve solves the current on the wall of an open
  tube, around its bonded rim and across a continuous square sheet.
  The tube has the same height, radius and driven interval as the wire
  controls. All three omit the BNC connector and cable.

All models use the measured frequencies as inputs. Double each
monopole impedance for Mann's equivalent dipole convention. The
infinite-plane models already give this value directly.

## Resistance and reactance

**Mean absolute errors, Ω.** The last column uses zero reactance as
the target at measured resonance. Bold compares the three solvers
separately for each ground assumption.

| Ground assumption | Solver | First six R | Last four R | All twelve R | All twelve X |
|---|---|---:|---:|---:|---:|
| Infinite | NEC-2 | 3.02 | 33.46 | 13.94 | **10.27** |
| Infinite | OpenNEC | 3.03 | 33.46 | 13.94 | **10.27** |
| Infinite | Antsolve | **2.28** | **33.09** | **13.46** | 11.22 |
| Finite | NEC-2 grid | 4.20 | 6.16 | 5.55 | **4.53** |
| Finite | OpenNEC grid | 4.20 | 6.16 | 5.56 | **4.53** |
| Finite | Antsolve sheet | **1.02** | **4.31** | **2.10** | 5.39 |

On the four longest rods the finite boundary removes most of the
resistance error in all three programs. On the six shortest, the wire
grids increase mean error. Antsolve's advantage in resistance narrows
when all use the same screen dimensions. A lower resistance error
alone does not establish a better resonance prediction.

**Individual equivalent resistances, Ω.** Bold marks the closest
displayed value with the finite square. The last two columns are
diagnostics for NEC-2, the integrated radiated power divided by input
power and the absolute complex impedance change on refinement.
[Both programs' results](wire.csv) include the two angular grids.

| Height (mm) | Measured R | NEC-2 | OpenNEC | Antsolve | Power ratio | Mesh change (Ω) |
|---:|---:|---:|---:|---:|---:|---:|
| 74 | 64.30 | **64.18** | **64.18** | 63.83 | 100.98% | 3.27 |
| 109 | 67.84 | 69.84 | 69.84 | **66.00** | 96.38% | 1.39 |
| 151 | 66.62 | 73.90 | 73.91 | **67.52** | 94.12% | 1.58 |
| 192 | 70.26 | **71.14** | **71.14** | 69.20 | 95.09% | 2.55 |
| 243 | 70.95 | 82.24 | 82.24 | **71.02** | 90.09% | 2.79 |
| 295 | 78.11 | 81.76 | 81.76 | **79.92** | 91.10% | 2.26 |
| 346 | 78.21 | 88.85 | 88.86 | **78.24** | 92.20% | 5.70 |
| 398 | 59.86 | 65.99 | 65.99 | **58.10** | 94.41% | 3.66 |
| 499 | 46.12 | 50.07 | 50.07 | **46.92** | 97.43% | 1.50 |
| 601 | 39.01 | 45.98 | 45.98 | **44.23** | 98.61% | 0.71 |
| 702 | 39.05 | 45.35 | 45.35 | **43.95** | 98.75% | 0.37 |
| 803 | 38.17 | 45.60 | 45.60 | **44.48** | 99.08% | 0.32 |

## Energy and refinement

On each solver, switching from coarse to fine changes the complex
impedance by over 1 Ω for the first nine rods on wire grids and
none on the surface meshes. The largest changes are 5.70 Ω and
0.50 Ω respectively. The coarser grids give mean resistance errors
of 6.90 Ω for both wire programs, compared with 2.12 Ω for Antsolve's
coarse sheet.

Both wire programs exceed the 1% power discrepancy on **10 of 12**
fine grids, and nine coarse grids. Doubling the angular steps changes
any power ratio by less than 0.00011. The [surface check](observe.py)
keeps the maximum absolute power discrepancy over the nominal, half
and double drive widths. It is below 10⁻⁹ on both meshes.

An energy discrepancy can be expressed in equivalent ohms. At the same
feed current, the difference between the input resistance and the
resistance implied by the radiation integral is
$R_\mathrm{in}(1-P_\mathrm{rad}/P_\mathrm{in})$.

* For the 243 mm rod the NEC-2 resistance error is +11.29 Ω and the
  discrepancy accounts for 8.15 Ω of the input resistance.
* For the 803 mm rod the error is +7.43 Ω and the discrepancy is
  only 0.42 Ω. Power balance alone cannot explain that miss.

This is a diagnostic on the same currents. All comparisons above use
the original terminal values. We apply no efficiency correction.

## Reproduce

From the checkout, the first two commands score the saved evidence.
For new predictions use the [same executables](../expanded/replay.md#executables)
and set `ref` and `onec` as described there. The finest screen on the
74 mm rod uses 3,000 segments. The native driver allows 120 seconds
per calculation.

~~~sh
python -S -m research.validation.square.wire_check
python -S -m research.validation.square.wire_check --csv > square-comparisons.csv
python -S -m research.validation.square.wire --native "$ref" "$onec" > wire.csv
~~~

The joined file has one row per height and solver. A blank power
ratio for Antsolve means only the absolute discrepancy bound was stored.
The segment counts belong to the entire wire antenna. Surface unknown
counts are per symmetry sector.
