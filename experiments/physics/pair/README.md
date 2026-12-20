# Current crowding on parallel cylinders

**One extra angular mode per wire recovers the exact differential pair.
A real return conductor changes the answer.** At 1.01 diameters between
axes, the same approximation on an in-phase pair with an off-axis return
gets impedance within 1% and overstates its spacing slope by a factor of
seven. Two geometry-dependent modes plus four ordinary harmonics per
close wire bring that slope error below 0.05%.

This is a control for the [close-conductor proposal](../../../research/physics/close-conductors.md).
It solves the **transverse** problem on infinite, parallel circular metal
cylinders in vacuum. There are no ends, bends, feed gaps, radiation or
finite skin depths here. All fixtures are synthetic and specified below.
No NEC executable or deck is needed.

From the repository root with NumPy and PyTorch, use one CPU thread.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest experiments.physics.pair.test_section
python -m experiments.physics.pair.study --check
```

## Differential pair

Set the centers to $(-x,0),(x,0)$ in units of radius $a$, so $D=2ax$.
Write $f=2\pi a K_z/I_0$, where $I_0$ is the modal current scale and
the means of $f$ are $+1,-1$. With $y=\sqrt{x^2-1}$, the exact impedance
and small-skin-depth resistance factor over isolated wires are

$$
Z=\frac{\eta_0}{\pi}\operatorname{acosh}x,\quad
Z_x=\frac{\eta_0}{\pi y},\quad L=\frac{x}{y},\quad L_x=-\frac{1}{y^3}.
$$

We use $\eta_0=376.730313668$ Ω. Divide slopes by $2a$ for derivatives
per unit center spacing at fixed radius. The surface profile follows
[Boulé, equations 39–40](https://arxiv.org/pdf/2305.11827#page=6).
The [skin-loss check](../../../research/physics/conductor-loss.md)
uses the PEC current in a first-order resistance estimate, consistent with
[Patel et al., §4.1](https://arxiv.org/pdf/1303.5452#page=9). Skin depth must
be small compared with both gap and radius.

F$p$ retains both sines and cosines through order $p$. D adds the complete
higher harmonics of the differential solution with a **free** amplitude on
each wire. The table shows signed percentage errors.

| $x$ | Basis | $Z$ | $L$ | $Z_x$ | $L_x$ |
|---:|:---|---:|---:|---:|---:|
| 1.1 | Uniform | +77.75 | −58.34 | −58.34 | −100 |
| 1.1 | F1 | +19.04 | −30.99 | −30.99 | −82.53 |
| 1.1 | F7 | +0.035 | −0.255 | −0.255 | −2.37 |
| 1.01 | F12 | +2.49 | −8.53 | −8.53 | −36.45 |
| 1.001 | F48 | +1.56 | −6.06 | −6.06 | −28.46 |
| 1.001 | F96 | +0.017 | −0.143 | −0.143 | −1.33 |
| 1.001 | F1+D | <1e−10 | <1e−10 | <1e−10 | <1e−10 |

At $x=1.1$ the exact values are 53.19137 Ω, 2.400397, 261.68031 Ω per
unit $x$ and −10.39133 per unit $x$. The F1+D sweep from $x=5$ down to
$1+10^{-8}$ had a maximum relative error of $1.13\times10^{-9}$ over the
four quantities. Its scaled shape matrix condition grew from 1.02 to 39.54.
The tiniest gaps stress arithmetic only.

**A derivative trap.** Freezing D while differentiating still reproduces
$Z_x$ at the exact solution. Its energy is stationary under all changes of
profile preserving the means. The frozen derivative understates the magnitude
of $L_x$ by 9.68% at 1.1, 46.17% at 1.01 and 78.09% at 1.001. Keep the
profile in the differentiation graph and test a second observable.

## Add a return and change the drive

Place a third wire of radius 0.7 at $(0.4,3)$. The in-phase drive is
$(0.5,0.5,-1)$. C adds an independent profile derived from the in-phase
pair with a remote return. Only the first two wires receive D and C.
F4+D+C uses 28 free angular coefficients across the three wires, F8 uses 48.
All slopes move the first two centers only. Errors are signed percentages.

| $x$ | Basis | $Z$ | $L$ | $Z_x$ | $L_x$ |
|---:|:---|---:|---:|---:|---:|
| 1.1 | F1+D | +0.368 | −1.18 | +89.88 | −51.39 |
| 1.1 | F1+D+C | +0.169 | −0.936 | +9.53 | −18.59 |
| 1.1 | F4+D+C | +0.00150 | −0.00909 | +0.158 | +0.187 |
| 1.01 | F1+D | +0.934 | −2.24 | +596.9 | −8.19 |
| 1.01 | F8 | +0.00293 | −0.269 | +10.16 | −51.82 |
| 1.01 | F4+D | +0.00326 | −0.0258 | +3.82 | −1.60 |
| 1.01 | F4+D+C | +0.00178 | −0.00981 | −0.0422 | −0.107 |

At 1.01 the reference $Z_x$ is −3.9070 Ω per unit $x$. The small slope
makes a useful test for design optimization. The drive $(1,-1,0)$ makes
the third wire a floating guard. We also solved the sum of both drives.
These three solves determine the symmetric $2\times2$ quadratic forms for
impedance and heat. The largest absolute generalized eigenvalue of the
error against the reference bounds the relative error over **every real
neutral drive** on that geometry. At 1.1 and 1.01 respectively, F4+D+C
gave 0.001504% and 0.001781% for impedance, 0.009156% and 0.021505% for heat.
Slope errors here and below apply only to the sampled drives.

For a separate three-gap case set all radii to one and the third center to
$(0,1.1\sqrt 3)$, with currents $(1,-0.6,-0.4)$. At $x=1.1$ the triangle
is equilateral. F1+D on the first pair alone misses $Z$ by 10.96%.
Giving each wire one D and one C per neighbor, even with F0, reduces this
to 0.272%. With F4+D+C on all three edges, errors in $Z,L,Z_x,L_x$
stay below 0.35% at both spacings. The third center stays fixed.

## What to take forward

Use the two pair profiles as trial functions in the
[finite surface formulation](../../bends/surface.py#L157), retaining low
angular harmonics where another wire breaks symmetry. Test independent
axial and hoop currents, local continuity and end fields before drawing
conclusions about finite feeders. The cross section alone cannot predict
the sharing of current between antenna arms or the feed impedance.

The [implementation notes](method.md) derive the closed integrals, conditioning
treatment, independent collocation check and two local physics diagnostics.
