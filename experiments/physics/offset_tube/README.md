# Circular tube crossing a projected sheet edge

For the [blind offset test](../offset/protocol.md), the 1 V peak drive gives
**11.982 + j11.710 Ω**. Increasing the plate distance from 35 mm raises
the reactance by about **1.063 Ω/mm** locally. Both accepted and radiated
powers are 21.3431 mW. The [prediction and controls](results.csv) were
computed without seeing the line result.

| Quantity | Value | Derivative per metre of increasing distance |
|---|---:|---:|
| Impedance in Ω | 11.9820 + j11.7103 | 114.88 + j1062.74 |
| Field along p in V | −0.362116 − j0.002033 | 22.7338 − j1.5828 |
| Field along q in V | −0.741668 − j0.320480 | 22.9667 + j41.0226 |

The far field uses the [specified polarizations](../joint/receive-protocol.md)
and the global origin. With $e^{j\omega t}$, a source at $r'$ contributes
phase $e^{jk\hat n\cdot r'}$. Translating the sheet to $x=-d$ includes
$e^{-jk\hat n_x d}$ in every solve. The wire retains its 180 mm offset
in $y$. We recompute both currents and field at $d\pm0.125$ mm.
Doubling the step changes the field derivative by 0.0245%.

## What moved the prediction?

Each change below is a percentage of the prediction, using complex magnitudes
and the two-component field norm. The CSV marks last refinements with
`last=1`. Every individual step meets the protocol targets. These
differences do not bound the remaining discretization error.

| Control on the same circular metal | Z | Field | Z slope | Field slope |
|---|---:|---:|---:|---:|
| 64 instead of 96 axial orders | 0.00117 | <0.00001 | 0.00234 | <0.00001 |
| Drop second angular harmonic | <0.00001 | <0.00001 | <0.00001 | 0.000018 |
| Keep only angular means | 0.059 | 0.055 | 0.036 | 0.150 |
| Double interior cell widths along y | 0.254 | 0.240 | 0.408 | 0.901 |
| Double interior cell widths along z | 0.095 | 0.124 | 0.031 | 0.262 |
| Double outer cell widths on both axes | 0.503 | 0.360 | 0.073 | 0.834 |
| Add cuts at the projected feed and crossing | 0.059 | 0.040 | 0.010 | 0.094 |

The reference keeps 96 axial orders and angular orders 0 through 2 on
the exact 1 mm radius circle. Even the mean-only control permits
circumferential current. The drive averages axial current over the central
$0.5/21$ m of continuous metal at 299.792458 MHz.

The 40 × 40 sheet uses cuts at $250\sin(i\pi/40)$ mm for $-20\le i\le20$.
The interior extends to $|i|=12$ (202.3 mm), and doubling merges
neighboring cells in pairs. `half` merges pairs everywhere.
`crossing` instead splits cells beside the projected feed and edge crossing
and their reflections on both axes, giving 44 × 44 cells.
Raising the sheet self integration order from 12 to 16 and the mutual
sampling from 144 × 8 tube nodes and 4 × 4 Gauss points per rectangle
to 176 × 10 and 6 × 6 moves all four quantities by less than 0.000001%.

## Method and reproduction

The [electric surface equation](../../../research/physics/conducting-surfaces.md)
uses [rectangular rooftops](../clearance/method.md) with all four mirror
sectors. The [tube](tube.py) extends the [spectral open cylinder](../coupled/method.md)
to include both angular phases and both axial parities. For
$t=s/(0.25\,\mathrm m)=\sin\theta$, the axial basis uses
$U_n=\cos(n\theta)/n$ for odd orders and $\sin(n\theta)/n$ for even
orders. Independent hoop currents use $dU_n/dt$ and
$1/\sqrt{1-t^2}$, including uniform loops. With kernel $e^{jqt}$,
the transform of $U_n$ is $\pi J_n(q)/q$ for odd $n$ and
$j\pi J_n(q)/q$ for even $n$. Opposite parities have zero self interaction.
The [coupled solve](model.py) eliminates all four sheet sectors and
recovers their currents before integrating radiation over the sphere.
The largest relative power mismatch is below $2\times10^{-11}$.

From the repository root with NumPy and SciPy, run

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.offset_tube.test_model
python -m experiments.physics.offset_tube.study experiments/physics/offset_tube --read
python -m experiments.physics.offset_tube.study .build/offset_tube
```
