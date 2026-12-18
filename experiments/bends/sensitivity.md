# Which parts of the conductor affect the feed?

**The strongest current crowding and the largest contribution to a port measurement can occur in different places.** On the doublet at 7.1 MHz, the two ends contribute with opposite signs to the reactance change. The small correction along the long paired wires accumulates. The behavior differs for resistance.

## Restricting the solution

In this experiment the wire is a circular sheet. Compare a uniform axial current with [angular order 1](methods.md#surface-equation). Allow the extra axial and circumferential currents only in a named region and solve again. Keep the mean axial current free everywhere. At the boundary of the region, keep just the mean of the shared axial current to preserve continuity. Use exactly the same matrix integrals, axial mesh and impressed field in all solves on a given geometry.

For the doublet, the upper and drive regions are the portions inside cubes centered on the top and bottom of the line, with half-side 0.30 m. The paired spans between them run from $z=1.30$ to $14.70$ m. The remaining wire consists of the outer arms. The [level 4 experiment](evidence/regions.csv) has 392 panels and 783 unknowns in the uniform model. Each change below is relative to the uniform model.

| Where extra currents are allowed | Unknowns | Change in R (mΩ) | Change in X (mΩ) | Remaining complex impedance difference to unrestricted order 1 (mΩ) |
| --- | ---: | ---: | ---: | ---: |
| Upper region | 1,299 | +22.206 | −36.437 | 140.815 |
| Drive region | 1,181 | −42.847 | +37.198 | 69.672 |
| Both regions | 1,697 | −20.645 | +0.764 | 99.549 |
| Paired spans only | 1,339 | +7.388 | +100.278 | 20.055 |
| Outer arms only | 1,259 | +0.0003 | −0.0005 | 100.792 |
| All except outer arms | 2,261 | −12.666 | +99.993 | 0.0006 |
| Everywhere | 2,741 | −12.665 | +99.992 | 0 |

The same ordering of the end contributions holds at levels 2 and 3. Restricting angular freedom to the long paired spans reproduces much of the reactance change and gives the wrong sign for the resistance change. For the compact elbow the extra currents within 22 mm of the corner in each coordinate account for −122.52 mΩ of the −132.18 mΩ change in reactance in this experiment. The [transverse line profile](tem.md) gives a separate physical check on the long spans. Small port changes say little about angular resolution needed for [tangential fields](boundary.md).

### A separate accounting by reciprocity

The restricted solves above interact, so their differences need not add. There is also an exactly additive signed decomposition of the discrete correction. [The implementation](reaction.py) uses the complex **transpose**, because reciprocity gives $A=A^T$. For the same unit drive $b$, write $x_0$ for the uniform solution lifted into the larger space and $x_1$ for the full solution. Split $x_1$ into its mean axial part and $e$, everything else, including any mean hoop current.

The drive does no work on $e$. Testing $A x_0$ with the mean part of $x_1$ gives $Y_1=b^T x_1$. Testing with all of $x_1$ gives $Y_0=b^T x_0$ by reciprocity. Thus

$$
Z_1-Z_0=Z_1 Z_0 (Y_0-Y_1)=Z_1 Z_0\, e^T A x_0.
$$

Group the last expression by where the **test** current lies. At level 4 the signed contributions to reactance are −37.864, +37.081, +100.776 and −0.00046 mΩ for the upper, drive, paired and outer-arm regions. Their sum recovers the full shift to rounding. Each contribution involves sources everywhere. This is a partition of complex reaction, distinct from power flow and from changing where the model has degrees of freedom.

## Differentiating the design

Move both tips outward by the same distance $h$ along their respective axes. This increases the tip-to-tip reach sum by $2h$. Keep each bend, the drive, panel ordering and angular order fixed. In the [direct check](evidence/slopes.csv) difference two resolved impedances at $+h$ and $-h$. In the [reciprocal check](evidence/derivatives.csv), solve once at zero. For fixed drive,

$$
A x=b,\qquad Z=(b^T x)^{-1},\qquad
\frac{dZ}{dh}=Z^2 x^T\frac{dA}{dh}x.
$$

Transport the current with the panel by holding its axial profile in panel fraction fixed. Preserve the product of panel length and hoop coefficient, so both contributions to the divergence scale inversely with panel length. Difference just the operator evaluated on this fixed current at the two perturbed geometries. The right-hand side is unchanged in those coordinates. Both paths still use numerical differences. The second avoids solving for the perturbed currents and checks the discrete derivative independently of those solves.

| Level 4 geometry | Order | Last step per tip | Reciprocal estimate (Ω/m) | Absolute difference from two solves (Ω/m) |
| --- | ---: | ---: | ---: | ---: |
| Compact 10 mm bend | 2 | 31.25 µm | +651.36044 + j3826.02265 | 0.000034 |
| 50 mm doublet | 1 | 1.25 mm | −366.60656 + j758.79586 | 0.000586 |

The difference falls by approximately four per halving at levels 2 and 4. Axial resolution still matters. At fixed 5 mm step and order 1, the doublet slope changes from −366.644 + j758.841 at level 2 to −366.614 + j758.802 Ω/m at level 4. The [reduced wire slope](wire.md#radius-sweep-for-the-surface-comparison) at level 4 is −366.338 + j758.541 Ω/m. These slopes concern two symmetric changes to the tips. A moving drive needs additional terms. The checkout solver provides a numerical check for a future differentiable implementation. It does not register an operator or gradient with PyTorch.

## What a symmetric objective cannot see

For another design direction use reaches $10-\delta$ and $10+\delta$ metres. Keep total reach, the paired wires and the source fixed. Define $I_+$ and $I_-$ as total axial currents on the positive and negative $y$ conductors, both measured toward **increasing** $z$. The common and differential currents are $(I_++I_-)/2$ and $(I_+-I_-)/2$. Take the RMS over the paired straight length of each complex peak phasor. Three-point Gauss on each segment integrates the squared magnitude of a quadratic exactly. These are spatial averages, with no additional factor for temporal RMS.

| Exchange $\delta$ | Common (mA) | Differential (mA) | Ratio | Impedance (Ω) |
| ---: | ---: | ---: | ---: | ---: |
| 0 | below $10^{-11}$ | 1.55365 | numerical zero | 357.77930 − j932.70922 |
| 5 mm | 0.001903 | 1.55365 | 0.12249% | 357.78211 − j932.71230 |
| 10 mm | 0.003806 | 1.55365 | 0.24497% | 357.79054 − j932.72154 |
| 1 m | 0.369096 | 1.55899 | 23.67534% | 496.11190 − j1065.30505 |

These are [level 3, order 1](evidence/common.csv). Level 2, order 2 gives 23.67525% for the last row. The imbalance is also present in the uniform axial solution. Both conductors carry solved currents in all cases. Resolving angular variation on each conductor and allowing common current on the pair are different modeling choices.

A half-turn around the vertical through the feeder exchanges the two shapes and reverses the imposed field. Linearity then requires $Z(-\delta)=Z(\delta)$, even differential current and odd common current. [The test](common.py) solves both signs, compares the complex currents at $z=8$ m and checks both transverse field components on a rotated sphere with the source sign restored. All pattern differences were below $1.3\times10^{-12}$ relative.

At symmetry the impedance derivative in this exchange direction is zero. The common-current derivative at $z=8$ m is about **−0.02455 + j0.42537 mA/m** at both small steps. This is a useful optimizer test. A scalar objective that depends only on impedance cannot detect that response to first order. An even penalty such as squared common current also has zero gradient at exact symmetry. Use a signed response or evaluate deliberate small asymmetries when testing sensitivity to imbalance.
