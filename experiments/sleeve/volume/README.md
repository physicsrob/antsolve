# Wall loading of a jacketed doublet above soil

At 7.1 MHz keep the [feeder](../../../examples/feeder_wall.py), its 1 V peak
drive and the soil ($\epsilon_r=13$, $\sigma=0.005$ S/m) fixed. Cover the
whole 1 mm radius PEC tube, including bends and drive, to 1.5 mm radius
with $\epsilon_r=2.3-0.01j$. Keep the 1.2 × 0.15 × 2.4 m wall centered
at $(0,0.301,2.5)$ m, with $\epsilon_r=4-0.2j$. This leaves 199.5 mm
between the jacket and the nearest wall face.

For each mesh, subtract the jacketed solution without the wall from the
solution with it. Measure $\Delta Z=1/I_{\rm wall}-1/I_0$ in Ω, its
complex derivative for wall motion along $+y$ in Ω/m, and heat deposited
in the wall in W. In the CSV, `air_Z` and `bare_` powers refer to the
no-wall solution. Both retain soil and the same wire. The separate
`--bare` run removes the jacket in **both** systems.

The [volume calculation](../../field/slab/method.md) uses cubic
polarization cells, its own wire-to-wall integrals and spatial Sommerfeld
reflections including the wall's return to itself. It uses the earlier
wire assembly and the same jacket matrix as the surface solver. The
[study](study.py) checks both wire bases, frames and drives before adding
this matrix to the wire impedance. Agreement tests the wall response
under the shared wire model. It cannot establish the accuracy of the
jacket treatment.

## Results

The [coated calculation](volume.csv) gives $295.95219 - j696.60858$ Ω
without the wall and $295.70916 - j696.31427$ Ω with it. Wall heat is
about 1.8% of jacket heat. The powers balance to within
$8.3\times10^{-11}$ of accepted work on all six meshes.

| Observation with jacket | Fine volume result | Largest change | Control |
| --- | ---: | ---: | --- |
| Added impedance | −0.243033 + j0.294313 Ω | 0.243% | Wall cells |
| Motion slope | 2.65738 − j3.37156 Ω/m | 0.363% | Wall cells |
| Wall heat | 11.4932 nW | 0.326% | Wall cells |
| Jacket heat with wall | 638.00 nW | 0.027% | Wire panels |
| Common current with wall | −0.44005 + j2.14551 µA | 0.148% | Wall cells |
| Differential current with wall | 0.24485 − j1.35635 mA | 0.0103% | Wire panels |

## Resolution and limits

Use 196 wire panels, angular order 1, wire quadrature 10 and 64 × 8 × 128
cubes. Compare with six and seven cells across the thickness. The central
plane passes through cell centers with seven and between cells with six
or eight. All six physical faces stay on grid boundaries. This varies
grid alignment together with cell size. Separately reduce the near-cell
rule from 8 to 7, field samples per tile from 12 × 6 × 10 to 10 × 5 × 8,
and wire panels to 98.

Apply the [slab limits](../../field/slab/protocol.md) to each absolute
difference divided by the larger of the fine volume magnitude and the
stated floor. The [replay](check.py) checks the volume refinements and
any supplied surface values. The [paired comparison](../site/README.md)
checks surface refinement and the differences between the two methods.

| Quantity | Floor | Between methods | Each refinement |
| --- | ---: | ---: | ---: |
| Complex $\Delta Z$ | 0.01 Ω | <1% | <0.5% |
| Complex $d\Delta Z/dy$ | 0.1 Ω/m | <3% | <1.5% |
| Wall heat | 1 nW | <1% | <0.5% |

For each coated solution require less than 0.1% movement in total
impedance and 0.5% in jacket heat on each refinement.
Accepted work must balance sky, soil, jacket and wall power to 0.1% for
each solution. Jacket heat is $\tfrac12\Re(i^H Z_{\rm jacket}i)$.

## Uncoated control

The [bare run](bare.csv) repeats the angular order 1 observation in the
[original soil calculation](../../field/slab/soil.csv). The complex
impedance changes agree within $6\times10^{-12}$ Ω. From six to eight
cells the change moves by 0.243%, its derivative by 0.363% and wall
heat by 0.326%.

## Currents at 8 m

The [optional current comparison](currents.py) integrates the metal
current around each leg with **upward positive** on both sides. The
subscripts indicate the sign of the leg's $y$ coordinate. The half-sum
$C=(I_++I_-)/2$ and half-difference $D=(I_+-I_-)/2$ are the common
and differential currents at this cut. Both use the same solved states
as the impedance comparison. Symmetry should cancel the no-wall common
current to within $10^{-10}$ A. Apply the [site limits](../site/protocol.md)
to complex current differences with a 0.1 µA floor. Require less than 2%
between methods and 1% on refinement for $C$, and less than 0.1% on both
for $D$. Here $|C/D|=0.15891$% with the wall and $|C|$ stays below
$10^{-15}$ A without it. A single cut does not locate a maximum along
the line.

## Reproduce

Use Python with NumPy, SciPy, PyTorch and a C++17 compiler with OpenMP
for regeneration. Replay needs only the standard library.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.sleeve.volume.study "$out/bare.csv" --cache "$out/wire" --bare
python -S -m experiments.sleeve.volume.check "$out/bare.csv" --bare
python -m experiments.sleeve.volume.study "$out/volume.csv" --cache "$out/wire"
python -S -m experiments.sleeve.volume.check "$out/volume.csv"
python -S -m experiments.sleeve.volume.currents "$out/volume.csv"
~~~

For comparison with a separate surface solve, append
`--surface="$delta_z" --surface-slope="$dy_z" --surface-heat="$heat_w"`
to the impedance replay. Use Python complex syntax for the impedance and slope,
and watts at 1 V peak for the wall heat.
The current replay accepts `--common="$c"` and `--differential="$d"`
for the complex surface predictions with the wall, in amperes.
