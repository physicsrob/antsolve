# Angular quadrature checks

Compare the integrated reflected electric point dyad with the independent
[Hankel contour](../../physics/earth/derivation.md) at order 36 and with
the explicit image for a perfect conductor. Use the contour without
image subtraction and repeat at order 28. The TE and TM conventions,
medium, phasors and observation coordinates are shared. The azimuth
integration, radial path, tail and branch treatments differ.

Use the three diagonal components and the radial-vertical component
in the horizontal separation frame. Also test their derivatives in
$a=k(z+z')$ and $b=k\rho$. For each of these three rows divide the
largest absolute component difference by the larger of the maximum
reference component magnitude and $10^{-7}$. Compare order 10 with
the reference and with order 16. Require a maximum difference of
0.01% for the dyad and 0.03% for either derivative, half those
limits for both refinements. Record order 6 separately as an exploratory
check. Matched air must give exactly zero reflected field.

1. Use the [doublet and support](../../../examples/feeder_clearance.py)
   at 50 mm clearance and 7.1 MHz. Construct only the geometry. Test
   opposite arm tips over soil, the feed to support over soil and sea,
   and the feed to a detached probe 30 m along x and 2 m higher.
2. For other pairs take $k=1$ rad/m with both points at $z=a/2$.
   Place a small square at the source and a probe at the receiver.
   Use horizontal direction $(3/5,4/5)$ for the separation.

| Medium | $a$ | $b$ |
| --- | ---: | ---: |
| Matched air | 0.3 | 1 |
| Perfect electric plane | 0.3 | 3 |
| Perfect electric plane | 20 | 3 |
| Soil at 300 MHz | 0.04 | 0.13 |
| Sea at 300 MHz | 0.04 | 0 |
| Soil at 300 MHz | 0.3 | 3 |
| $4$ lossless | 0.5 | 1.25 |
| $13$ lossless | 0.04 | 0.13 |
| $81$ lossless | 0.1 | 0.3 |
| $13-10^{-9}j$ | 0.5 | 1.25 |
| $1+10^{-6}-10^{-6}j$ | 1 | 1 |

Soil and sea are $(13,0.005)$ and $(81,5)$ in relative permittivity
and S/m, with $\epsilon=\epsilon_r-j59.96(299.8/f_{\rm MHz})\sigma$.
Power and induced current checks are separate from this point study.
