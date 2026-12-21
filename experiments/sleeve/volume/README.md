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
any supplied surface values. Surface refinement needs its own check.

| Quantity | Floor | Between methods | Each refinement |
| --- | ---: | ---: | ---: |
| Complex $\Delta Z$ | 0.01 Ω | <1% | <0.5% |
| Complex $d\Delta Z/dy$ | 0.1 Ω/m | <3% | <1.5% |
| Wall heat | 1 nW | <1% | <0.5% |

Accepted work must balance sky, soil, jacket and wall power to 0.1% for
each solution. Jacket heat is $\tfrac12\Re(i^H Z_{\rm jacket}i)$.

## Uncoated control

The [bare run](bare.csv) repeats the angular order 1 observation in the
[original soil calculation](../../field/slab/soil.csv). The complex
impedance changes agree within $6\times10^{-12}$ Ω. From six to eight
cells the change moves by 0.243%, its derivative by 0.363% and wall
heat by 0.326%.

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
~~~

To compare fine values from a separate surface solve, append
`--surface="$delta_z" --surface-slope="$dy_z" --surface-heat="$heat_w"`
to the replay. Use Python complex syntax for the impedance and slope,
and watts at 1 V peak for the wall heat.
