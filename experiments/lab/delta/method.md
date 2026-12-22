# Comparing sparse dipole measurements with Antsolve

[Results](README.md) · [Fixed inputs](protocol.md) · [Figure audit](../fixture/)

## Forward problem

The [study](study.py) uses the public [insulated dipole API](../../../docs/insulation.md).
For instance, the nominal 0.44 wavelength point is

~~~python
from antsolve import Antsolve
from antsolve.solvers.axial import Jacket, VoltageSpan

s = DefaultSolver().solve_dipole(
    length=0.2032, radius=0.000315, frequency_hz=0.44 * 299.8e6 / 0.2032,
    jacket=Jacket(0.00185, 2.3), feed=VoltageSpan(0.002), level=1,
)
print(1000 * s.current.item())  # 11.4374 - 6.0317j mS at 1 V peak
~~~

Lengths are in metres at the API boundary. The radii in the alternate
case are 203.2/640 and 5.84 times that in mm. The horizontal coordinate
is always labelled length times frequency divided by 299.8 Mm/s.
Changing the tip-to-tip length leaves the frequency labels fixed.

[Baseline](base.csv), [outer frequencies](wings.csv),
[full variations](curves.csv), [local cases](screen.csv) and the
[alternate radii](inch.csv) retain each complex result. Most local
cases use 0.41–0.44 in 0.01 steps. The capped exposed-tip and bare
cases have separate local brackets. The broad baseline extends from
0.10 to 0.80. All materials are nondispersive in this study. These are
symmetric Maxwell calculations in free space. They omit the feed cable,
finite metal loss, mounting hardware and asymmetries.

## Numerical evidence

Between computed frequencies, interpolate the smooth complex impedance
on four nearby nodes including the bracketing pair. Invert to obtain
admittance. Bisect the first downward susceptance crossing in the
central band. Estimate its correction by dividing a direct residual
susceptance by the local interpolated slope. [Direct controls](controls.csv)
include the interpolated zeros, intermediate frequencies and mesh
refinements on both flanks. The original data include all 199 solves.

| Check | Largest observed difference |
| --- | ---: |
| Central interpolation, 14 comparisons | 0.000051 mS |
| Outer interpolation, 4 comparisons | 0.029 mS |
| Level 1 against level 2, 10 pairs | 0.00041 mS |
| Estimated crossing correction, 8 zeros on two levels | 0.00000070 wavelengths, about 0.001 MHz |
| Far-field integral plus dielectric heat against source work, 28 controls | 6.2 parts per million |
| Uncondensed equation residual | 0.30 parts per million |
| Against [earlier finite-element code](../../physics/jacket/jiao.csv), 22 ordinates | 0.00171 mS |

The earlier solver has separate assembly and elimination with the same
axisymmetric formulation. The larger 0.05 mS comparison allowance was
set in advance. The controls support it empirically for these curves.
They cannot bound every untested frequency or the error in the physical
assumptions.

## Plot-reading boxes

[Raw signed errors](ordinates.csv) are prediction minus reading in
mS. A column ending in `_miss` gives the distance between the two
admissible intervals, zero when they intersect. Keep the measured
conductance and susceptance coordinates separate. The [central scores](scores.csv)
split at 0.435 according to the protocol. Each RMS is an unweighted
average of squared ordinate errors followed by the square root. A
point is central only if its whole horizontal interval falls between
0.36 and 0.51. The broad sheet response supplies the wing comparison.

For a reading at x, [bound](curves.py) the model over the whole interval
from x − dx to x + dx. Split at the interpolation knots. On each piece
use the cubic Taylor expansion of impedance Z around its midpoint.
The triangle inequality bounds the minimum magnitude of Z from below
and the magnitudes of its first two derivatives from above. Apply

    |Y″| ≤ 2 |Z′|² / |Z|³ + |Z″| / |Z|²

to bound the error of the secant by max |Y″| times interval length
squared divided by eight. Bisect until this error is at most 0.001 mS.
Extend the resulting ordinate intervals by this amount and by 0.05 mS
for numerical resolution. Compare with the reading ± dy. This checks
overlap with the interpolated model including the stated allowances.
It is a necessary test. Success cannot establish agreement with the
true antenna or resolve shared calibration errors.

For the [reported crossings](landmarks.csv), use the closest
opposite signs and linear interpolation. If instead we use only the
markers whose sign is unambiguous and allow the full abscissa error,
the sign brackets extend from 630 to 665 MHz on Jiao and 614 to
660 MHz on Miller and Burke. These loose bounds illustrate why a
comparison at a single inferred resonance can be misleading.

## Horizontal scale

This [additional diagnostic](scale.csv) followed the primary comparison.
For fixed dimensionless geometry and nondispersive material, changing
all lengths by a factor s replaces the model abscissa x by sx. A
length-only perturbation of the metal has its own full-wave controls.

Take the measurement marker with B nearest zero in the central band.
Every scale in [0.9, 1.1] maps that marker's horizontal interval into
the computed band. For each model with zero at r, the two model boxes
on [0.36, r − 0.001] and [r + 0.001, 0.51] both exclude the observed
near-zero B interval. Thus any feasible scale lies in

    (r − 0.001) / (x + dx) ≤ s ≤ (r + 0.001) / (x − dx).

Carry that entire interval to the final two central B markers, including
each marker's horizontal allowance. No best scale is selected. All
seven model shapes fail at both markers on both renderings.

## Reference plane

A shift along a lossless line of real impedance Z₀ preserves the
magnitude ρ of (1 − Z₀Y)/(1 + Z₀Y). With conductance positive, the
maximum over a rectangular admittance box occurs at a corner. For
fixed conductance it grows with |B|, and for fixed B the only interior
stationary point in G is a minimum. Let q = (1 − ρ)/(1 + ρ) for this
maximum. The entire constant-reflection circle lies inside

    q ≤ Z₀ G ≤ 1/q
    |Z₀ B| ≤ 2ρ / (1 − ρ²).

Use siemens here. These generous limits allow an arbitrary phase at
every frequency. [Two Jiao readings](planes.csv) still fall outside for
50 Ω and two for 75 Ω. The wider Miller and Burke boxes permit all
single-ordinate checks. So do 100 and 150 Ω for both plots. The latter
two represent the impedance doubling in an ideal monopole-image
comparison. They do not identify how the specimen was measured.
A pure shunt reactance leaves G unchanged and misses six of seven
Jiao conductances and five of eight Miller and Burke conductances.

## Reproduce

From the repository root the following commands need only Python's
standard library. They read the stored simulation results, compare
with the independently digitized markers and verify the figure.

~~~sh
python -m experiments.lab.delta.check
python -m experiments.lab.delta.compare
python -m experiments.lab.delta.plot
~~~

To repeat the expensive part, install the normal CPU PyTorch and
NumPy dependencies. Use a fresh directory to keep the earlier evidence.
Each solve is written before the next begins. The controls use the
previously calculated grid.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.lab.delta.study "$out" all
python -m experiments.lab.delta.check "$out" "$out/crossings.csv"
python -m experiments.lab.delta.compare --folder "$out" --write "$out"
~~~

Compare the discrepancies with the stated tolerances. Last digits may
vary across numerical libraries.
