# How much do the wall and soil fields change the jacket response?

Use the [7.1 MHz site](../site/protocol.md) with perfect metal and a
1 V peak drive. Keep the radii at 1 and 1.5 mm, with the annulus flush
to both rims and continuous around the bends and across the drive.
Both cases include soil ($\epsilon_r=13$, $\sigma=5$ mS/m). Put the
$4-j0.2$ wall at its fixed position, 199.5 mm from the outside of the
annulus, then remove the wall. The jacket starts as air in both cases.

Write $\epsilon_j=1+u-j\tau$. The observables are the wall-induced
differences in **slopes**, with wall minus without wall. For each separate
air solution use its own feed impedance $Z$ and the
[volume identities](../born/README.md)

$$
Z_u=-\frac{jkZ^2}{\eta}\int E\cdot E\,dV,\qquad
P_\tau=\frac{k}{2\eta}\int |E|^2\,dV.
$$

Here $P$ is heat in the jacket alone. Expand the two products with
$E=E_m+E_w+E_s$. The direct fields come from the metal current ($m$)
and both electric and magnetic wall currents ($w$). The reflected field
($s$) includes all those sources. Removing $E_w$ and $E_s$ **only in the
integrals** leaves the metal current and port normalization unchanged.
So the metal-only estimate still includes the change in current caused by
the environment. It retains the dynamic field of that current.

The [projected solver](../../../antsolve/solvers/joint/_projected.py)
at `188fd5e` adds the axial mean and first angular moments of jacket
current to the surface currents that interact with the wall and ground.
The port measures the physical metal current. At $\epsilon_j=1$ the
polarization vanishes, so both currents coincide. Their derivatives
can differ. This allows a response to the wall and reflected fields
even in the limit of vanishing contrast.

[Differentiate](solve.py) the joint solve at air in direction $-j$ with
forward mode. Multiply the impedance tangent by $j$ to get $Z_u$.
Use the metal and wall currents from the same solve as air sources
for the field calculation, retaining the solver's magnetic-current
normalization $M/\eta$.

[Sample](integrate.py) both sides of the line without a symmetry assumption.
The direct terms are recorded inside the regular ground field calculation.
Group observations above and below 14.9 m to keep the wide arms out of
the low-altitude box used to select the reflection quadrature. Check
the split against unsplit evaluations at the coordinate extrema of each
group on the low rule. Reflection order is 10 throughout.

## Controls

The [guide](../site/study.py) uses 98 panels on the wire with angular
order 1, an 8 × 1 × 16 wall mesh concentrated near the wire, assembly
order 8 and mutual order 6. The wire control uses 196 panels and orders
10 and 7 at the same angular order. The wall control uses 6 × 1 × 12
with the guide wire and orders. Its no-wall solution is identical to the
guide's. The low and high volume rules use 3 × 3 × 4 and 4 × 4 × 8
nodes per half panel in graded arclength, log radius and azimuth.

## Results

All five air solves reproduced the saved port impedances, gave zero
jacket heat and matched each saved current array within $10^{-9}$
in relative norm. This allowed us to reuse all field integrals.

Compare the full integral with the jacket solver on each mesh separately.
Report the magnitude of the relative complex difference in $\Delta Z_u$
and the signed relative bias in $\Delta P_\tau$, both relative to the
full integral.

| Grid and rule | Full $\Delta Z_u$ (Ω) | Jacket $\Delta Z_u$ (Ω) | Error | Full $\Delta P_\tau$ (nW) | Jacket $\Delta P_\tau$ (nW) | Bias |
|---|---:|---:|---:|---:|---:|---:|
| Guide, low | 0.368846 − j0.203640 | 0.368831 − j0.203630 | 0.00409% | 85.2620 | 85.2622 | +0.00018% |
| Guide, high | 0.368846 − j0.203640 | 0.368831 − j0.203630 | 0.00410% | 85.2627 | 85.2622 | −0.00067% |
| Wire, low | 0.368629 − j0.203570 | 0.368627 − j0.203569 | 0.00067% | 85.3009 | 85.3007 | −0.00020% |
| Wall6, low | 0.368137 − j0.203112 | 0.368122 − j0.203102 | 0.00415% | 85.1744 | 85.1747 | +0.00032% |

On the high rule the metal contribution alone gives
$0.368448-j0.203221$ Ω and $85.5490$ nW. Adding wall and reflected fields
changes these by **$+0.3980-j0.4184$ mΩ and $-0.2863$ nW**. Most
of the change comes from the metal-wall cross term, $+0.3989-j0.4192$
mΩ and $-0.2869$ nW. The field of the wall alone contributes only
$+0.00073$ nW. The negative cross term means that the fields partly
cancel in the integrated jacket loss. All terms involving a reflected
field together change the paired results by only $+0.13-j0.23$ µΩ and
$-0.14$ pW.

The earlier static charge model (`d75fda2`, data in `7d6a877`) gave
$0.368380-j0.203170$ Ω and $85.5446$ nW on the guide, close to the
metal-only integral. Its discrepancies against the full high rule were
0.157% and +0.331%. The projected result differs by 0.133% and
−0.335% from the metal term alone and by **0.0041% and −0.00067%**
from the full integral. The revision also changed the end and
near-field terms, so this comparison measures the combined effect.

The following changes are relative to the guide with the low rule.
The external contribution is the full integral minus the metal term.

| Change | Full $\Delta Z_u$ | Full $\Delta P_\tau$ | External $\Delta Z_u$ | External $\Delta P_\tau$ |
|---|---:|---:|---:|---:|
| Higher volume rule | 0.00007% | +0.00085% | 0.270% | −0.269% |
| Finer wire and higher orders | 0.054% | +0.046% | 0.425% | −0.376% |
| Coarser wall | 0.210% | −0.103% | 0.235% | −0.234% |

The wall mesh changes the full impedance slope by more than the
discrepancy between methods on the same mesh. Pairing the calculations
keeps this movement out of the comparison. The two volume rules give
opposite signs for the small remaining heating bias on the guide. Only
the guide has a higher volume rule to test this sensitivity.
These controls measure sensitivity to the selected meshes. They do
not bound the continuum error or resolve a finite jacket contrast.

## Reproduce

The first command checks the saved terms using only Python's standard
library, including Cauchy bounds on the signed cross terms. A fresh run
uses NumPy, PyTorch and C++17. Use one thread per library and a private
scratch directory. The wall control shares the guide's no-wall result.

~~~sh
python -S -m experiments.sleeve.siteborn.check
python -m unittest experiments.sleeve.siteborn.test_integrate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=.build/siteborn
for grid in guide wire wall6
do
    python -m experiments.sleeve.siteborn.solve "$grid" --output "$out/$grid.csv" \
        --currents "$out/$grid" --cache "$out/cache"
    python -m experiments.sleeve.siteborn.integrate "$grid" low \
        --output "$out/$grid-low.csv" --currents "$out/$grid"
done
python -m experiments.sleeve.siteborn.integrate guide high \
    --output "$out/guide-high.csv" --currents "$out/guide"
python -S -m experiments.sleeve.siteborn.check --folder "$out"
~~~

After a change only to the material model, repeat the
[solve](solve.py) commands and the last command. With saved currents
present the solve checks the source signature, input impedance and
individual current arrays before writing the new slopes. Changes to
the underlying air solution require fresh field integrals.
