# The surface prediction

This page preserves the first prediction, sealed before the volume
comparison. For the current solver see the [repeat calculation](../rotation/README.md)
after correcting a sensitivity to rigid rotation. Both searches choose
6.55 mm to the precision shown in the guide.

The [optimizer](../../../examples/place_block.py) moves only the dielectric.
It knows the target of +4.50 Ω, the available travel from 0 to 10 mm and
the measured change in reactance on its current mesh. Write
$X(x)=\operatorname{Im}[Z_{\rm block}(x)-Z_{\rm air}]$ in ohms. Reverse
mode gives the slope of this scalar calculation, including the response of
the tube and plate. In millimetres the next position is

$$
x_{\rm next}=\max(0,\min(10,x+(4.50-X(x))/X'(x))).
$$

The [design record](design.csv) contains **all** four solves. The first
linear prediction calls for a change of +0.7222 Ω. Moving 7.8390 mm
actually adds +0.8988 Ω. Correcting by −1.2426 mm changes the reactance
by −0.1702 Ω. The last correction is −0.0484 mm. At the resulting
6.547989 mm of travel, the face of the block still clears the wire
by about 27.45 mm.

![Block position and measured Newton iterations](../../../docs/figures/place_block.svg)

At that position the search mesh gives 4.500009 Ω. The
[finer surface mesh](design-fine.csv) gives 4.486435 Ω. The number of
digits is for replay. The mesh change alone is three orders of magnitude
larger than the remaining optimization error.

## Separate the numerical controls

Use the [specified dimensions and origin](../reference/protocol.md).
The driven span stays 500/21 mm long. The polygon vertices are always 1 mm
from the wire axis. The count of shared edges on the open tube is
$(3N_z-1)N_\phi$. An $n \times n$ reflector grid has $3n^2-2n$ currents.
With $m$ cells along a cube edge there are $18m^2$ electric and the same
number of magnetic coefficients. Allow all angular variations on each tube.

| Calculation | Axial intervals | Sides | Plate cells per edge | Cube cells per edge | Unknowns with block |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Search](design.csv) | 26 | 8 | 12 | 4 | 1,600 |
| [Metal control](metal.csv) | 52 | 8 | 12 | 6 | 2,944 |
| [Solid control](solid.csv) | 52 | 12 | 16 | 4 | 3,172 |
| [Primary prediction](fine.csv) | 52 | 12 | 16 | 6 | 3,892 |
| [Axial control](axial.csv) | 78 | 12 | 16 | 6 | 4,828 |

The search uses a lossless cube. The four comparisons in the lower rows
use $\epsilon_r=2-0.2j$ in two positions. The fine mesh also rechecks
the lossless design. The metal control changes the polygon and reflector
together. The axial check varies only the lengthwise cuts. These are
observed changes under specific refinements. They cannot bound every
source of error.

## What is recorded

[The measurement code](../prediction.py) uses one forward tangent for
rigid motion along $+x$ and another for real permittivity at fixed loss.
The tangents pass through assembly, a complex128 solve and the field
evaluation. Both solves must recover the same complex values. The
[live tests](../../../tests/joint/test_solve.py) also vary loss, then
compare the full forward and reverse derivatives with finite differences.

- `air_` is the result with the entire dielectric interface removed and
  the same metal. `dZ` is the complex change from that result in ohms.
  `dP` and `dQ` are changes in the two complex components of
  $r e^{jkr}E$ in volts, with a 1 V peak feed and fixed phase origin.
- `dx_` records a slope per metre. `deps_` records a slope per unit of
  relative permittivity. The unperturbed result is constant in both.
  Real and imaginary columns remain separate until the comparison.
- The three powers are in watts. `imbalance` is
  $(P_{\rm radiated}+P_{\rm heat}-P_{\rm feed})/P_{\rm feed}$.
  `residual` is the larger relative linear solve residual from the two
  tangent runs. The `edges` column counts independent coefficients.
- On the primary mesh also solve for short-circuit current under two
  plane waves. `receive_p` and `receive_q` measure relative discrepancy
  with the transmitted complex field. `flux10_W` and `flux16_W` are
  inward Poynting fluxes on a cube of half-width 51 mm. The integration
  box moves with the dielectric and encloses no metal.

## Reproduce in a fresh directory

Run from a source checkout with the [surface requirements](../../../docs/dielectrics.md).
Use the [reference setup](../reference/README.md) for the separate
SciPy volume calculation. These commands run the full predictions.
For a quick trial, substitute `--mesh smoke --extra` for a single run.
The full comparison excludes that small trial.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
work=$(mktemp -d)
s="$work/surface"
v="$work/volume"
mm=$(python -m experiments.joint.prediction --search --out "$s")
python -m experiments.joint.prediction --mesh fine --extra --design-mm "$mm" --out "$s"
for grid in metal solid axial
do
    python -m experiments.joint.prediction --mesh "$grid" --out "$s"
done
python -m experiments.joint.reference.study all "$v"
python -m experiments.joint.reference.study all "$v" --design-mm "$mm"
python -m experiments.joint.compare --surface "$s" --volume "$v" --write
~~~

For the original independently saved results, run
`python -S -m experiments.joint.compare`. It checks the [recorded
comparison](comparison.csv) without importing the solver. See the
[overall findings](../README.md) for the interpretation.
