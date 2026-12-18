# Does the power deficit move with the cuts?

**Yes. Moving one cut on each arm reduced the deficit inside the original 0.72 m box by 90% on the finer grid. The largest sampled deficit grew by 52%.** Its new location followed the change in panel length. Redistributing more of the straight arm at the same total count reduced that peak by 84%.

This follow-up uses the same [rounded 5 cm doublet](protocol.md) at 7.1 MHz. A passive upper region of a perfect conductor should export zero real power. A negative result indicates an apparent deficit. We kept all physical dimensions and the 1 V drive fixed. The positions of the cuts on the straight arms were the only solver input that changed within each level.

## The controlled change

Let $q$ denote level 1 or 2. In [the first scan](local.md#a-box-can-miss-a-discrepancy-on-a-straight-wire), each arm has panels of length $0.20/q$ m immediately before $|x|=0.70$ m. The next panel is 2.5203 or 1.3264 m long.

* **One cut.** Move the first cut beyond 0.70 m inward from 3.2203 or 2.0264 m to $|x|=0.70+0.20/q$ m. Thus the two panels adjoining 0.70 m have equal length. The following panel now spans 0.90–5.2384 m or 0.80–3.2203 m.
* **Smooth spacing.** Preserve the outermost $3q$ tip-graded panels per arm. Redistribute the inner $7q$ panels between 0.70 and 9.7489 m by cubic Hermite interpolation in normalized panel index. Match the derivatives of the uniform and tip-graded coordinate functions at the two ends. [Implementation](transition.py)

Each row uses the quadratic mean axial mode, one sine and cosine harmonic, and independent current around the tube. We solved once per row, then measured [the same 152 upper boxes](evidence/transition_cuts.csv) from 0.05 to 6 m. The measurements extend past the next untouched cut for both one-cut cases. We sampled every 0.10 m from 0.10 through 6 m, adding the 0.05 m cut, close neighbors of 0.70, 0.80 and 0.90 m and samples on and 20 mm either side of farther panel boundaries. Peaks are sampled maxima in magnitude, with signs retained.

| Panels | Arm layout | At 0.72 m (µW) | Peak (µW) | Peak half-side (m) | Impedance shift (ppm) | Field shift (ppm) |
| ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 98 | Original | −3.357 | −3.385 | 0.730 | 0 | 0 |
| 98 | One cut | −0.593 | −3.227 | 0.935 | 84.84 | 38.21 |
| 98 | Smooth spacing | −0.886 | −0.895 | 0.715 | 5.91 | 1.54 |
| 196 | Original | −1.504 | −1.504 | 0.720 | 0 | 0 |
| 196 | One cut | −0.153 | −2.292 | 0.830 | 1.58 | 2.07 |
| 196 | Smooth spacing | −0.142 | −0.233 | 1.317 | 0.43 | 0.29 |

[Impedance and field shifts](evidence/transition.csv) are relative to the original grid at the same count. They use $|\Delta Z|/|Z|$ and the sphere-integrated complex field difference in relative $L^2$ norm for the same drive. Each solution accepts about 179 µW. The changes in global quantities give little indication of these spatial errors.

The [strip powers](local.md#how-to-sample-between-panel-boundaries) isolate the arms. On the finer grid, increasing the half-side from 0.699 to 0.701 m added −0.466 µW on the two arms before the one-cut move and −0.048 µW after. Across 0.799 to 0.801 m the values were +0.014 and −0.721 µW. The added vertical-wire power changed by less than 0.000001 µW in either comparison. This evidence supports repeating the measurement at several positions when evaluating a mesh. A lower sampled peak establishes neither convergence of the physical model nor an optimal grading law.

## Why a sharp change is possible on straight wire

Write $D=\partial_s I+\partial_\phi H$ for the effective divergence in the [cut formulation](local.md#potential-at-the-crossing). Its jump $\Delta D$ is the right limit minus the left limit along increasing $s$. Even though axial current is continuous, its derivative can jump.

On a straight tube of radius $a$, each fixed angular order $m$ has the same leading singularity at small axial separation $d$. The kernel is averaged over angular difference $\delta$.

$$
K_m(d)=\left\langle\cos(m\delta)\frac{e^{-jkR}}{4\pi R}\right\rangle,\qquad
R^2=d^2+4a^2\sin^2(\delta/2),\qquad
K_m(d)=\frac{\log(8a/|d|)}{4\pi^2 a}+O(1).
$$

The coefficient follows by integrating $1/\sqrt{d^2+a^2\delta^2}$ near $\delta=0$. Subtracting 1 from the cosine or the exponential leaves an integrable bounded contribution to the average. The constant inside the logarithm only affects the finite part. Locally $\partial_s\Phi$ is the convolution of this kernel with $\partial_s D$, whose impulse at the cut has strength $\Delta D$. All other terms in the local real work per unit length stay bounded. Its logarithmic term is therefore

$$
L\log\frac{8a}{|s-s_0|},\qquad
L=-\frac{\eta}{8\pi^2ka}\operatorname{Im}\langle I(s_0,\phi)^*\Delta D(\phi)\rangle .
$$

This singularity integrates to finite power. Let $A(w)$ be the power on a strip of half-width $w$ centered at the cut, divided by $2w$. Then $[A(w/2)-A(w)]/\log 2$ approaches $L$. [The test](test_transition.py) compares this prediction with the measured strip differences at 2.5 and 1.25 µm half-widths. At level 2 the original sum of $L$ on the two arms at 0.70 m is **−79.445 µW/m**. The one-cut move reduces it to **−9.072 µW/m** and introduces **−122.001 µW/m** at 0.80 m. At both sites across all three layouts the measured coefficients agree within 0.0003 µW/m. This term explains the sharp dependence on measurement location. It captures only the logarithmic part and can vanish for a nonzero jump depending on current phase.

## Reproduce

The scan splits the test intervals, keeps the solved source panels intact in the weak operator, and uses order 8 for both weak and ring integration. The tests compare with fully subdivided quadrature and verify the original current and charge on the shorter intervals. Use the SciPy environment and a C++ compiler from the checkout root.

~~~sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m experiments.bends.transition /tmp/arm-cuts
python -m unittest experiments.bends.test_scan experiments.bends.test_transition
~~~
