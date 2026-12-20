# Solving the doublet with paired angular profiles

**Extend the free harmonics onto the straights and change the basis on
the long paired span.** On the [9 m / 11 m doublet](README.md), allowing
three harmonics on the arcs and drive still left 20,957 nA of peak
differential angular error on the feeder. About 63 mm of extra freedom
on the adjoining straights cut this to 95 nA. At the same coefficient
count, ordinary first harmonics outside that region left 1,286 nA.

## The moving boundary

All [196-panel solutions](evidence/solutions2.csv) share a single
[smooth-tube matrix](../../bends/surface.py) for the 7.1 MHz, 1 V peak
drive. F1 through F3 keep every sine and cosine through the indicated
order everywhere. The three alternatives keep F3 on the drive, all
four arcs and a margin beyond each tangent. The remaining horizontal
arms keep F1. A shared axial trace takes the more restricted space.

* **Local** keeps F1 on the remaining paired span.
* **CD** replaces the two facing first cosines on the paired span with
  the common and differential [static profiles](../coupled/method.md#two-transverse-shapes).
  Each first sine stays free. Each conductor keeps its independent mean.
* **D** gives the same differential profile to both channels. The two
  amplitudes are still independent.

For each common or differential [axial current](README.md#predicting-the-current-around-each-wire)
compare the complex angular variation with F3, removing the mean.
The local error in amperes is
$[\sum_{m>0}(|\Delta A_m|^2+|\Delta B_m|^2)/2]^{1/2}$.
Its maximum over both ends of each straight feeder panel is also its
maximum throughout the panel. The nonconstant coefficients interpolate
linearly, so the norm is convex. The final column gives $|Z-Z_{F3}|$.

| Space | Upper / lower margin (mm) | Unknowns | Peak C (nA) | Peak D (nA) | Port (µΩ) |
| --- | ---: | ---: | ---: | ---: | ---: |
| F1 | — | 1,369 | 3,998 | 24,500 | 93.69 |
| F2 | — | 2,151 | 243 | 2,948 | 0.632 |
| Local | 62.64 / 63.72 | 1,901 | 270 | 1,286 | 20.94 |
| CD | 0 / 0 | 1,613 | 3,860 | 20,957 | 10.26 |
| CD | 2.32 / 2.36 | 1,709 | 1,193 | 6,226 | 2.084 |
| CD | 18.56 / 18.88 | 1,805 | 208 | 664 | 0.113 |
| CD | 62.64 / 63.72 | 1,901 | 57.6 | 94.8 | <0.01 |
| CD | 148.48 / 151.04 | 1,997 | 15.1 | 27.0 | <0.01 |
| CD | 290 / 295 | 2,093 | 4.41 | 8.14 | <0.01 |
| F3 reference | — | 2,933 | 0 | 0 | 0 |

For CD **both peaks track the first restricted ring below the upper turn**
at every margin on both grids. With a 62.64 mm upper margin, the peak is at
$z=14.92736$ m. The fixed cut 10 mm below the turn sees just 0.449 nA C
and 0.739 nA D. A probe left at the turn misses most of the remaining
error. The [98-panel grid](evidence/solutions1.csv) gives peaks of 52.5
and 92.8 nA at this margin. At 18.56 mm its D peak is 381 nA versus
664 nA on the finer grid. The choice of margin matters more than a small
port difference would suggest.

**How much does the separate common shape add?** At 62.64 mm on the
finer grid, D and CD have almost the same peak errors. At mid-height,
using CD reduces the relative error in the common second cosine from
0.0793% to 0.00137%. The angular RMS difference there falls from 185 to
3.20 pA. The [first prediction](README.md) tied the cosine amplitude to
the mean. Both spaces here give it a free complex amplitude. That
freedom allows D to reverse the sign of the first cosine. The distinction
between the two tails is small at 25 diameters.

## Implementation and limits

The [real projection](reduced.py) uses matched cuts at equal heights.
Let $c,d$ be the unit vectors of positive-order cosine coefficients in
the two static profiles. On side $s=+1,-1$ the axial cosine vector along
the **path** is $(s c u_C+d u_D)/\sqrt{2}$. The nonconstant divergence
has separate coefficients $(c v_C+s d v_D)/\sqrt{2}$. Traversal reverses
the sign of axial current on the descending side. Divergence is a scalar.
The columns are orthogonal across the pair even when $c,d$ are nearly
parallel on one wire. The existing [mixed basis](../../bends/methods.md#surface-equation)
reconstructs hoop current. Solve $P^T A P y=P^T b$ and recover $x=P y$.
This prototype assembles the full matrix. The coefficient saving alone
establishes no runtime or memory saving.

The [fourth-order check](evidence/audit.csv) uses 98 panels and increases
the base integration order from 8 to 12. Free F3 differs from F4 by 252 nA
peak D on the feeder. CD with **local F4** and the 62.64 mm upper margin
differs from F4 by 92.8 nA. The local shape comparison survives, while
F3 itself still has appreciable angular error at a tangent.

For the same check let $e=x_{F4}-x$. Galerkin orthogonality and reciprocity
give $Z-Z_{F4}=Z Z_{F4} e^T A e$ with an ordinary transpose. Direct
subtraction and this reaction differ by up to 2.34 nΩ. Avoid ranking
the smallest port differences. Increasing integration resolution shifted
F3 by 0.73 µΩ, and changing the axial grid moved F3 by 0.33 Ω.
[Direct radiation](../../bends/fields.py) agrees with port work within
$10^{-12}$ relative across the study. The [checks](test_reduced.py) include
a divergence-free current through the interfaces and a fresh 11 m / 9 m
solve that reverses the common mean and preserves the differential mean
and impedance.

A [passive ring test](passive.md) tracks this moving error without a
richer solution and checks a second arm imbalance. Its fourth-order
probe finds a limit to extending the margin. The [compact elbow](../bends/README.md#moving-the-interface)
and this long feeder sample different local fields.

## Reproduce

Use NumPy, SciPy and a C++17 compiler with OpenMP. Run from the checkout.
The main command accepts `--level 1` or `--level 2` for one mesh.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.physics.doublet.solve /tmp/doublet
python -m experiments.physics.doublet.solve /tmp/doublet --audit
python -m unittest experiments.physics.doublet.test_reduced
~~~
