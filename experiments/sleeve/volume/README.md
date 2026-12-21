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
reflections including the wall's return to itself. It shares the
insulation model with the surface solver, including the projection of
polarization current and charges on both annular ends. Agreement tests
the wall and its coupling under this model. It cannot establish the
accuracy of the projection or end treatment.

For the [copper doublet](copper.md) we also kept the metal and
polarization currents separate during the entire wire solve.

## Which current enters the solve?

The [study](study.py) first checks the wire frames, current bases and
drive. Eliminating the jacket polarization changes both the impedance
matrix and the excitation. The slab solver uses this reduced system
for the no-wall solution and all feedback from the wall. Its current
$H$ includes projected polarization. Free-space radiation, reflection
and excitation of the wall all use $H$.

Recover the metal current $J$ separately for each state. For the
original tested unit drive $f$, the port current is $I=f^T J$. The
same $J$ gives both leg currents. Compute jacket heat from the
recovered internal field coefficients $y$ and the material mass matrix
$M$ as $-\tfrac12 k\eta\,\mathrm{Im}(\epsilon_r)\,y^H M y$.

Let $K H$ be the incident field at the wall, including ground reflection,
and $m$ its solved current moments. The part of the recovered port
current due directly to the fixed drive cancels in the wall difference.
The reciprocal checks therefore use the external currents $H_0,H$ and
the physical impedances $Z_0,Z$.

$$
\Delta Z=-Z Z_0\,m^T K H_0,\qquad
\frac{dZ}{dy_{\rm wall}}=-2 Z^2\,m^T
\frac{\partial K}{\partial y_{\rm wall}}H.
$$

A [small control](test_projection.py) solves a system with one
polarization mode and one wall mode both explicitly and by elimination.
It checks both currents, port work, heat, the 8 m cut, the reciprocal
difference and a centered displacement derivative.

## Results

The [coated calculation](volume.csv) gives $295.94379 - j696.58935$ Ω
without the wall and $295.70093 - j696.29526$ Ω with it. Wall heat is
about 1.8% of jacket heat. The powers balance to within
$8.3\times10^{-11}$ of accepted work on all six meshes.

The [surface calculation](../site/study.py) uses the same 196 wire panels
and 10 × 1 × 20 centered wall divisions. With the wall removed, the two
impedances agree within $1.7\times10^{-7}$ Ω. The surface differences
below use each method's own no-wall solution to calculate $\Delta Z$.

| Observation with jacket | Fine volume result | Largest volume change | Surface difference |
| --- | ---: | ---: | ---: |
| Added impedance | −0.242858 + j0.294091 Ω | 0.243% | 0.317% |
| Motion slope | 2.65545 − j3.36911 Ω/m | 0.363% | 0.348% |
| Wall heat | 11.4858 nW | 0.326% | 0.040% |
| Jacket heat with wall | 638.09 nW | 0.0016% | 0.00013% |
| Common current with wall | −0.43990 + j2.14478 µA | 0.148% | 0.214% |
| Differential current with wall | 0.24486 − j1.35633 mA | 0.00874% | 0.00003% |

Changing the wire mesh moves jacket heat and differential current most.
Volume resolution dominates the other four measurements. The two wall
heat predictions agree more closely than the change on volume refinement.
The difference between methods alone cannot bound the numerical error.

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
any supplied surface values. The [paired comparison](../site/check.py)
checks surface refinement and the primary comparisons between methods.
The jacket heat difference is a diagnostic because both calculations
share the jacket field model.

| Quantity | Floor | Between methods | Each refinement |
| --- | ---: | ---: | ---: |
| Complex $\Delta Z$ | 0.01 Ω | <1% | <0.5% |
| Complex $d\Delta Z/dy$ | 0.1 Ω/m | <3% | <1.5% |
| Wall heat | 1 nW | <1% | <0.5% |

For each coated solution require less than 0.1% movement in total
impedance and 0.5% in jacket heat on each refinement.
Accepted work must balance sky, soil, jacket and wall power to 0.1% for
each solution.

## Uncoated control

The [bare run](bare.csv) repeats the angular order 1 observation in the
[original soil calculation](../../field/slab/soil.csv). The complex
impedance changes agree within $6\times10^{-12}$ Ω. From six to eight
cells the change moves by 0.243%, its derivative by 0.363% and wall
heat by 0.326%.

At the same 1 V peak drive the jacket reduces $|\Delta Z|$ from
0.56125 to 0.38140 Ω (32.0%). Wall heat increases from 9.576 to
11.486 nW (19.9%). Subtracting the two **complex** shifts gives
$\Delta Z_{\rm coated}-\Delta Z_{\rm uncoated}=0.152827-j0.103951$ Ω.
Repeat that subtraction on the matching six- and seven-cell grids.
The results differ from the eight-cell value by 0.243% and 0.096%.

The earlier static jacket calculation in `7c5e29c` gave
$-0.243033+j0.294313$ Ω on the same fine grid. Including propagation,
projected polarization and annular end charges together moved
$\Delta Z$ by 0.074% of its new magnitude. This comparison cannot
separate the contributions of the individual changes.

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
for $D$. Here $|C/D|=0.15885$% with the wall and $|C|$ stays below
$10^{-15}$ A without it. A single cut does not locate a maximum along
the line.

## Reproduce

Use Python with NumPy, SciPy, PyTorch and a C++17 compiler with OpenMP
for regeneration. Replay needs only the standard library.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m unittest experiments.sleeve.volume.test_projection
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
