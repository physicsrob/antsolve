# Why the jacket lowers the dipole resonance by 79 MHz

**The radial electric field in the insulation accounts for 78.34 MHz
of the 78.66 MHz drop.** The outer half of each arm contributes
87% of the drop. Exposing just 4 mm of metal at each tip raises
the resonance by 9.37 MHz. Exposing the same length at the feed
lowers it by 0.34 MHz.

![Resonance falls from 702 to 623 MHz with rising permittivity. The last quarter of each arm contributes 45.33 MHz.](../../../docs/figures/jacket-loading.svg)

This explains the [modeled shift](../delta/) on a 203.2 mm open PEC tube
of radius 0.315 mm. The lossless jacket reaches radius 1.850 mm and ends
flush with the metal. A 1 V peak source acts across a 2 mm span of
continuous metal at the centre. The resonance here is the first downward
zero of input susceptance $B$. The experiment below changes only the
material distribution. The actual tip and feed geometry of the
[published measurements](../fixture/) remain unknown.

## Where the shift comes from

Follow the zero as the entire jacket's relative permittivity rises
from 1 to 2.3. At each step the [field derivative](method.md) gives
the change in admittance from each small region. Divide the change
in $B$ by the negative of its frequency slope to get the change in
resonance frequency. Integrate along the path. This accounts for the
field redistributing as the jacket loads the wire.

| Relative permittivity | Zero (MHz) | Slope (MHz per unit permittivity) | Conductance at zero (mS) |
| ---: | ---: | ---: | ---: |
| 1.000 | 702.13 | −131.16 | 13.899 |
| 1.394 | 664.02 | −71.43 | 15.293 |
| 1.932 | 635.64 | −38.97 | 16.467 |
| 2.300 | 623.47 | −28.10 | 17.010 |

The slope at the bare wire alone would predict a 170.5 MHz drop.
[All 17 steps](tracking.csv) together recover 78.66 MHz. Of that,
78.34 MHz comes from the radial field and 0.32 MHz from the axial
field. A [second calculation using only the two endpoint fields](method.md#a-check-using-only-the-endpoint-fields)
gives 78.35 and 0.31 MHz respectively.

**Why the ends matter.** Current falls to zero at the open ends.
By charge conservation, the gradient of current along the wire
sets its oscillating line charge. That charge drives a strong radial
electric field in the jacket. The outer 25.4 mm of each arm accounts for
45.33 MHz, the last 4 mm for 12.32 MHz and the last 1 mm for 4.32 MHz.
The first 4 mm from the feed contributes a small **upward** 0.44 MHz.

**Why the sign changes.** The derivative of $B$ depends on the
in-phase electric field squared *minus* the quadrature field squared,
with phase measured against the applied voltage. At the coated zero
the quadrature part supplies 98.6% of the integral of squared field
magnitude in the last 4 mm. Extra dielectric there reduces $B$.
Since $B$ falls with frequency at this zero, the zero moves down.
In the first 4 mm the source drives a field almost in phase with
its voltage. The quadrature share is only 1.0% and the sign reverses.
The [60 regional contributions](regions.csv) include both components,
three radial bands and ten axial intervals on each arm.

## What changes when the wire is exposed?

The preceding integrals allocate a **simultaneous** material change.
Removing only the tip insulation changes the field around the new
dielectric edge. The [following simulations](shifts.csv) each start
from the fully coated dipole and replace the specified material with air.
Both arms change equally. The radial and axial columns use the two
fields before and after that particular change.

| Removed per arm | Radial (MHz) | Axial (MHz) | Shift (MHz) | Zero (MHz) |
| --- | ---: | ---: | ---: | ---: |
| 1 mm at feed | −0.034 | −0.116 | −0.150 | 623.32 |
| 4 mm at feed | −0.226 | −0.117 | −0.343 | 623.13 |
| 1 mm at tip | +2.659 | +0.389 | +3.048 | 626.52 |
| 2 mm at tip | +4.969 | +0.440 | +5.409 | 628.88 |
| 4 mm at tip | +8.938 | +0.429 | +9.367 | 632.84 |
| 8 mm at tip | +15.661 | +0.407 | +16.068 | 639.54 |
| Inner 50 µm along full arm | +7.102 | −0.001 | +7.101 | 630.57 |

### How can a 50 µm air film move the zero by 7 MHz?

The film occupies 1.02% of the jacket volume. Close to a cylindrical
wire, a radial field varying as $1/r$ weights successive shells as
$r\,dr/r^2=dr/r$ in the field integral. That simple estimate gives
$\ln(0.365/0.315)/\ln(1.850/0.315)=8.32$% of the loading in this
layer. The full calculation gives 8.56%, or 6.73 MHz along the uniform
material path.

Introducing the film puts the radial field **normal** to the new
interface, where normal electric displacement is continuous. In the
replaced layer, the RMS radial displacement retains 96.5% of its old
value and the RMS radial electric field rises by a factor of 2.22.
These ratios compare the two zeros at the same drive voltage.
Holding the starting electric field fixed in the first derivative
predicts only +3.11 MHz. Linearizing in inverse permittivity, which
uses the starting displacement, predicts +7.16 MHz, close to +7.10.

At a 4 mm tip cut the radial field is **tangential** to the new face.
Over the exposed region it rises by a factor of 1.40, while the radial
displacement falls to 61.0%. The two linear predictions are +6.57
and +15.12 MHz. Solving for the redistributed field gives +9.37 MHz.

## Conductance and the upper shoulder

At the fully coated zero the [fixed-frequency derivative](slopes.csv)
is $-1.521-j11.311$ mS per unit permittivity. The frequency slope is
$-0.09964-j0.40245$ mS/MHz. Following the zero down by 28.10 MHz per
unit adds 2.80 mS per unit to the conductance derivative, making it
**positive** at +1.28 mS per unit. The total increase along the path
is 3.11 mS. Both states are lossless.

Exposing 4 mm per tip or reducing the entire jacket to permittivity
2.0 brings the zero within 0.25 MHz of 633 MHz in either case. Their
conductances at the zero differ by 0.43 mS. The [fixed-frequency
changes](shoulders.csv) also distinguish them. Each pair below gives
the change in $(G,B)$ from the flush case in mS.

| Length / wavelength | Expose 4 mm per tip | Reduce permittivity to 2.0 |
| ---: | ---: | ---: |
| 0.40 | (−2.426, +0.273) | (−2.602, −0.008) |
| 0.42 | (−0.691, +3.861) | (−1.133, +3.760) |
| 0.44 | (+2.370, +1.241) | (+2.132, +1.431) |
| 0.46 | (+1.352, −0.272) | (+1.279, −0.140) |

At 0.46 wavelengths both changes drive an already negative $B$ further
down. Moving the zero up can worsen the [upper-side discrepancy](../delta/).
These controls give reasons to measure the tip exposure and radial
contact directly. They supply no evidence that the historical specimen
had either modification.

## Reproduce the checks

[Protocol](protocol.md) · [Derivation and meshes](method.md)

From the repository root, the first command audits the archived tables
using only the standard library. The second redraws the figure.

~~~sh
python -m experiments.lab.partition.check
python -m experiments.lab.partition.plot
~~~

- The integrated and two-field shifts agree with the solved changes
  within 0.000002 MHz and 0.0000003 mS. These are internal checks of
  identities on a single grid.
- Five centred differences check frequency, uniform permittivity and
  three local material derivatives. Worst relative complex error is
  0.0013%.
- Refining the mesh and moving the absorbing region together changes
  the repeated shifts by at most 0.0023 MHz. The largest change in
  a checked regional or component contribution is 0.0016 MHz.
- Against the [Antsolve results](../delta/crossings.csv), the common
  zeros agree within 0.0027 MHz. The largest component difference at
  22 shared fixed-frequency points is 0.00065 mS. This tests a second
  numerical implementation of the same physical assumptions.

To recompute with NumPy and SciPy, use a fresh scratch directory.
The commands reuse saved field files by name if interrupted.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p .build
scratch=$(mktemp -d .build/partition.XXXXXX)
for stage in track changes refine fixed perturb
do
    python -m experiments.lab.partition.compute "$scratch" "$stage" || exit 1
done
python -m experiments.lab.partition.report "$scratch" track shifts fixed perturb
python -m experiments.lab.partition.check
python -m experiments.lab.partition.plot
~~~
