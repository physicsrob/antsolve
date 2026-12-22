# An open reflector behind a Gray-Hoverman antenna

At 300 MHz the electric surface equation gives **100.015% radiated
power relative to input** on the 16 × 16 grid. The [earlier magnetic
patch calculation](../../solvers/default/README.md#open-reflector)
gave 56.58% with 16 × 16 patches. The electric surface result also
reproduces the [previous research implementation](../../physics/reflector/public.csv).

| Plate grid | Independent plate currents | Input impedance (Ω) | Radiated / accepted | Complex field difference |
| --- | ---: | ---: | ---: | ---: |
| 8 × 8 | 176 | 9.5766 − j35.6816 | 100.01456% | 6.680% |
| 16 × 16 | 736 | 9.2395 − j37.0825 | 100.01498% | 0.678% |
| 24 × 24 | 1,680 | 9.1859 − j37.1421 | 100.01506% | reference |

The coarsest grid has the smallest power discrepancy and the largest
change in field on refinement. A power check alone would miss that error.

## What the public example checks

Use the [registered xnec2c example](../../../compatibility/acceptance/evidence/phase3/qualification/audit.json#L1185)
at 300 MHz. The [loader](../../physics/reflector/model.py) verifies the
input digest, keeps the 301 wire segments and drives tag 20 with 1 V
peak. The wire plane is at $y=0.10$ m. The SM and SC cards define a
0.8 × 1 m rectangle in the xz plane at $y=0$. Use this exact boundary,
grade the intervals toward the four edges, and split each cell into two
triangles with alternating diagonals.

This [experiment](hoverman.py) uses the installed
[metal equation](../../../antsolve/solvers/joint/metal.py), the
[coupled solve](../../../antsolve/solvers/joint/_system.py) and the new
[plate illumination and radiation routines](../../../antsolve/solvers/joint/fields.py).
The [previous reflector study](../../physics/reflector/README.md)
provides Antsolve's sinusoidal line currents and the reciprocal mutual
interaction between wires and plate. Those terms keep the original
wire model fixed during the comparison. This is a hybrid test in a
source checkout. It supplies no evidence for welded tubes or for
inferring an arbitrary contour from NEC patches.

## Integrate and then reverse the field

Add the line and plate fields as complex amplitudes at each direction
before integrating both polarizations over the sphere. Use 12 points
in cosine of polar angle and 24 uniform azimuths. The pattern difference
uses the weighted Euclidean norm of the complex field difference divided
by the corresponding norm on the 24 × 24 plate. Phase and amplitude
are referred to the same source.

At polar angle 60° and azimuth 30°, reverse the propagation direction.
Short the port and solve for the induced current under each of two
unit-amplitude plane waves, polarized along $\hat\theta$ and $\hat\phi$.
Each wave illuminates both the wires and the plate. With the peak
$e^{j\omega t}$ convention the transmitted $r e^{jkr} E$ in each
polarization should equal $-jk\eta I_{\rm short}/(4\pi)$ for these
unit excitations. Compare the norm of the two complex discrepancies
with the norm of the two transmitted components.

On the 16 × 16 grid the wire and plate contributions evaluated
separately give 18.464 and 10.493 mW. Their interference removes
25.793 mW. The combined field carries 3.163645 mW, compared with
3.163171 mW accepted by the port.

The relative transmit/receive discrepancy stays below $2.1\times10^{-14}$
on all three grids. This checks the reciprocity and phase conventions
of the discrete calculation. To test how much it depends on including
the plate, keep the solved currents fixed and omit the plate's outgoing
field. At 16 × 16 this changes the complex transmitted field in the
chosen direction by 329% of the full field.

## Reproduce

From the checkout root with NumPy, SciPy and PyTorch, use `--read`
to verify the [saved table](hoverman.csv) against the [earlier
measurements](../../physics/reflector/public.csv). This checks power
accounting and transmit/receive agreement without the original deck.
To recompute values, use a C++17 compiler and set the cache path to
the parent of the staged phase 3 qualification inputs. The small command
uses the 8 × 8 plate. The last command runs all three plate meshes.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.joint.metal.hoverman --read
python -m experiments.joint.metal.hoverman --cache "$COMPAT_CACHE" --small
python -m experiments.joint.metal.hoverman --cache "$COMPAT_CACHE" --write .build/hoverman.csv
~~~

[Conducting disk](README.md) · [Original analysis of open sheets](../../../research/physics/conducting-surfaces.md)
