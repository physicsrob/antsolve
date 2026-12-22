# Which wire integral should we use at a bend?

**The weak form with four analytical edges and 12 Gauss nodes per receiver panel is part of [`Galerkin()`](paths.md).** It passed all 25,389 complex component checks. On the 165 close nonparallel interactions from existing decks, the time for a scalar objective and gradient fell from 54.3 to 29.2 ms. The [source-first alternative](#a-source-first-reduction-using-only-the-constant-moment) also works well once we remove two sharp terms analytically. It needs just the constant source moment $J_0$ for values and provides a useful cross-check.

The [original question](../../research/galerkin-wire-integrals.md) concerns **one ordered segment pair** before impedance scaling, symmetrization or junction assembly. The [supplied derivation and evaluator](../../research/wire_integrals/README.md) and its reference data are unchanged. The work here uses the [existing hybrid study](README.md) with five interchangeable rules for close pairs. It retains the reduced thin-wire kernel, basis, mesh, receiver radius and the installed solver's treatment of junctions. The [full comparison](paths.md) follows this rule through the solver, including second derivatives and finite ground.

~~~python
import torch
from experiments.integration.line_systems import solver
from experiments.integration.models import tilted_pair

tilt_mrad = torch.tensor(0.5, dtype=torch.float64, requires_grad=True)
z = tilted_pair(solver("edges-12"), tilt_mrad)
slope, = torch.autograd.grad(z.imag, tilt_mrad)
print(z.item(), slope.item())  # X = -309.91 ohm, dX/dtilt = +24.60 ohm/mrad
~~~

Use `solver("weak")` for the simpler weak form and `solver("regular")` for the $J_0$ version. These checkout experiments cover free space and perfect ground. They exclude the extended kernel, interaction cutoff and saved systems. The analytical derivatives cover **first order**. Differentiating them again does not give a physical Hessian.

## Where the error enters

The earlier [sinusoidal line response](../galerkin/sinusoidal.py) implements the source-first identity. A [pointwise check](../../tests/test_galerkin_line_rules.py) agrees on all three columns at 17 points each on three different wires. Trouble arises when a source end projects into the interior of the receiver. A quadrature rule clustered at the receiver tips can step over the steep part of the field.

On the supplied `close_skew` geometry we changed only the receiver panels, retaining that field calculation and 12 nodes per panel. The worst absolute value error fell from 2.49 to $3.98\times10^{-13}$ and the worst absolute derivative error from 2,190 to $4.08\times10^{-9}$. Five derivative components still missed our tolerance. The [order sweep](evidence/line-orders.csv) shows why we also changed the integrand. The main gain comes from [integrating all four edges](#integrate-the-four-edges-analytically).

## A source-first reduction using only the constant moment

All lengths below include the wavenumber. For each receiving function $f(s)$ and source function $g(t)$ from $(1,\sin,\cos-1)$, use $s\in[-S,S]$, $t\in[-T,T]$ and write $[h]_t=h(T)-h(-T)$. For unit tangents $u,v$, displacement $\delta$ and receiver radius $a>0$, set

$$
\begin{aligned}
c &=u\cdot v,& z&=\delta+su,& p&=z\cdot v,& x&=t-p,\\
b^2&=a^2+|z\times v|^2,& R&=\sqrt{x^2+b^2},&
G&=e^{-iR}/R,& \ell_s&=\partial_s\log b,\\
R_s&=(b^2\ell_s-cx)/R,& J_g&=\int gG\,dt,&
E_g&=[gG]_t,& J_0&=\int G\,dt .
\end{aligned}
$$

The [source-first identity](../../research/wire_integrals/README.md#alternative-reduction-for-an-existing-line-field-solver) gives the field $F_g$ and hence the entry $M=\int fF_g\,ds$.

$$
\begin{aligned}
F_g &=\int g(cG-G_{st})\,dt=W_g-\partial_s E_g,\\
W_g &= cJ_{g+g''}-[g'(c+\ell_s x)G]_t
                +i\ell_s[g'' e^{-iR}]_t .
\end{aligned}
$$

The `source` rule integrates this expression directly. $g+g''$ has values $1,0,-1$ for the three columns. This is why only $J_0$ remains. The derivative $G_s$ can be very large at a nearby tip. The `corners` rule integrates $-\partial_s E_g$ by parts to give $\int (fW_g+f'E_g)\,ds-[fE_g]_s$. This keeps all four point charges. A second sharp term proportional to $\ell_s$ can remain near the source line.

### Remove that term too

Extract the static logarithm $H=[\operatorname{asinh}(x/b)]_t=\int dt/R$ and let $D_g=g'(p)H$. Rearrange the same integral by parts, including the trace of $D_g$.

$$
\boxed{M=\int\left(f(W_g-\partial_sD_g)+f'(E_g-D_g)\right)\,ds
            -[f(E_g-D_g)]_s.}
$$

For $g=1$ the new field is $cJ_0$. For $g_q=e^{iqt}$ with $q=\pm1$, put $y_q=R-qx$. Then $H_s=-[(c+\ell_s x)/R]_t$ and

$$
\begin{aligned}
W_q &=-i e^{iqp}\left[\left(\frac{q(c+\ell_s x)}{R}+\ell_s\right)e^{-iy_q}\right]_t,\\
\partial_s D_q &=e^{iqp}(-cH+iqH_s).
\end{aligned}
$$

Since $[\ell_s]_t=0$, subtracting the derivative replaces $e^{-iy_q}$ in the bracket by $e^{-iy_q}-1$. The identity $y_q(R+qx)=b^2$ gives

$$
y_q\left(\frac{q(c+\ell_s x)}{R}+\ell_s\right)=R_s+qc .
$$

Now $(e^{-iy}-1)/y=-i e^{-iy/2}\operatorname{sinc}(y/2)$, with $\operatorname{sinc}(z)=\sin(z)/z$ and $\operatorname{sinc}(0)=1$. The result used by `regular` is

$$
\boxed{W_q-\partial_sD_q=e^{iqp}\left(
 cH-\left[(R_s+qc)e^{-iy_q/2}\operatorname{sinc}(y_q/2)\right]_t
\right).}
$$

The endpoint factor has magnitude at most two, even for tiny $y_q$. PyTorch's normalized sinc takes argument $y_q/(2\pi)$. Take the difference of the two wave results divided by $2i$ for sine, and their mean minus $cJ_0$ for cosine minus one. The two waves need separate evaluations because $G$ is complex. The remaining logarithm and the trace still need graded receiver panels. This removes the explicit $\ell_s$ factor even at a small crossing angle.

For the supplied `weak` form, use the same boxed integration formula with $D_g=J_{g'}$ and $W_g-\partial_sD_g=cJ_g$. This uses the three line moments and avoids both field derivatives. [All five implementations](lines.py) use the same receiver panels and endpoint arithmetic.

## Integrate the four edges analytically

One more reduction improves the weak form. Expand $E_g$ and collect the two edges in each direction. Let $K_h(t)=\int_{-S}^{S}h(s)G(s,t)\,ds$, with the same radius as $J$. Then

$$
\begin{aligned}
M={}&\int_{-S}^{S}
   \left(c f(s)J_g(s)-f'(s)J_{g'}(s)\right)ds\\
 &+[f(s)J_{g'}(s)]_s
  +[K_{f'}(t)g(t)]_t
  -[f(s)[G(s,t)g(t)]_t]_s .
\end{aligned}
$$

This is `edges`. Every term after the first line now needs just evaluations at endpoints. In particular, the term $\int f'[Gg]_t\,ds$ has become $[K_{f'}g]_t$. **No point charge appears at any interior quadrature node.** For $f=g=1$ the result reduces to the area potential minus the signed sum of four corner values. This checks the signs.

In [PyTorch](lines.py), we add two reversed endpoint evaluations to the batch already needed for $J$. We add the area and edge terms before the large corner charges. The NumPy implementation uses the supplied `lines` function for both $J$ and $K$, including its quadrature fallback outside its analytical range. Neither route relies on cancellation across a wire junction.

### First derivatives

[The NumPy calculation](line_reference.py) uses the source-first identity in a different way. With centers fixed and this unscaled basis, $S$ occurs only in the integration limits. Leibniz's rule gives

$$
\partial_S M=f(S) F_g(S)+f(-S) F_g(-S).
$$

Both signs are positive. Interchange the axes and transpose for $\partial_T M$, keeping $a$ fixed. This avoids differentiating the motion of all the numerical receiver panels for the length derivatives. For $P=J_{g'}$, the new edge derivatives follow immediately from the supplied line partials,

$$
P_p=J_{g''}-[g'G]_t,\qquad
P_{\log b}=[(-xg'+iR g'')G]_t .
$$

At exactly coincident centers the kernel is even under simultaneous inversion of $s,t$. Odd products vanish for values, radii, lengths and rotations. Displacement derivatives have the opposite parity. The NumPy check imposes these exact zeros.

[The PyTorch calculation](../../antsolve/solvers/integrals/moments.py) supplies the first variation of the moments and leaves the rest to automatic differentiation. Using $x$ as the integration coordinate and $t=x+p$, let $C=J_{\cos}$, $D=J_{\sin}$ and $I=\int e^{-iR}\,dt$. With $dx_\pm=\pm dT-dp$ and $d\ell=d(b^2)/(2b^2)$, the total variations are

$$
\begin{aligned}
dJ_0 &= [G\,dx]_t - ([xG]_t + iI)\,d\ell,\\
dC &= [G\cos t\,dx]_t - D\,dp
     +[(-x\cos t-iR\sin t)G]_t\,d\ell,\\
dD &= [G\sin t\,dx]_t + C\,dp
     +[(-x\sin t+iR\cos t)G]_t\,d\ell .
\end{aligned}
$$

The implementation evaluates the primal moments once and adds their linear variations with increments `q - q.detach()`. These vanish in value and carry the required differential in both AD modes. The `-auto` controls differentiate the entire finite series instead.

### Numerical details

* [Pair selection](../../antsolve/solvers/integrals/pairs.py) retains direct quadrature for well separated segments, the [parallel primitive](derivation.md) for well-conditioned aligned pairs and subdivision of long segments. The receiver can be the shorter integration interval. Transposition is ordinary, and the physical radius stays with the original receiver.
* In the near rule both half lengths are at most 0.35 radians. Failing the last smoothness test implies $R < 3\max(S,T)+2\min(S,T)\le 1.75$. The degree 24 real-moment series has absolute truncation error at most $H\,1.75^{25}/25!<7.7\times10^{-20}H$ for $J_0$. The same recurrence gives $I$ through degree 23. For the weak form, the entire parts of the harmonic primitives use degree 32 with a common logarithm. The series bound covers truncation alone.
* At a shared endpoint, a Cartesian error $e$ can enter a derivative as $e/a^3$. Compute the four displacements with compensated products and sums. Locate nearby nodes relative to the closer receiver tip and use the nearer source end to form the transverse displacement. The [parallel shortcut](../../antsolve/solvers/integrals/parallel.py) also projects from these displacements. Its base frame removes the relative rotation of the source so the explicit tilt correction counts it once.
* For derivatives, the [independent reference](derivatives.py) forms the four point-to-point displacements as exact rationals from the input binary numbers before rounding to extended precision. This matters even in 80-bit arithmetic. Refining a quadrature rule leaves a systematic error at a corner unchanged.

## What passed

We regenerated the supplied [1,287 reference components](../../research/wire_integrals/entries.csv) byte for byte using the original verifier. It integrates the original Hessian kernel and its derivatives. For the other cases we used the independent NumPy area and point-charge quadrature, with two orders, 14 and 20, required to agree to $10^{-11}$ on each component.

For each case we compare nine complex entries and twelve first derivatives of each entry. These cover three displacements, three rotations of each wire about its own center, both half lengths and the receiver radius. A miss means $|z-z_{\rm ref}|/(1+|z_{\rm ref}|)>10^{-10}$. A small entry therefore has its own absolute tolerance even when a nearby entry is enormous.

| Order 12 with analytical edges | Cases | Largest absolute entry error | Largest absolute derivative error | Worst scaled error |
|---|---:|---:|---:|---:|
| [Supplied examples](evidence/line-inputs.json) | 11 | 1.47e−14 | 8.94e−12 | 6.16e−13 |
| [Earlier controls](evidence/line-checks.csv) | 33 | 1.15e−12 | 1.02e−8 | 6.80e−12 |
| [Rotated joints](line_data.py) | 8 | 1.21e−12 | 4.09e−8 | 3.32e−12 |
| [Angled pairs from existing decks](evidence/line-pairs.csv) | 165 | 4.46e−13 | 2.38e−9 | 1.59e−12 |

The 217 records include repeated geometries and image interactions. All 25,389 component checks passed. Among the 8,808 components with $|z_{\rm ref}|<10^{-8}$, the largest absolute discrepancy was $1.82\times10^{-12}$. The worst scaled discrepancy occurred on a well separated pair evaluated by the shared smooth rule. It therefore says little about the relative quality of the near rules.

### Which change mattered?

All methods in this table use the same selection of distant pairs and the same corrected parallel primitive. The first row retains the [previous nearby quadrature](quadrature.py). All other rows share the new anchored coordinates. The first two columns of counts cover the [stress cases](evidence/line-checks.csv) and [actual deck pairs](evidence/line-pairs.csv).

| Near rule | Misses in 6,084 stress components | Misses in 19,305 deck components | Worst scaled error overall |
|---|---:|---:|---:|
| Previous hybrid, 14 | 30 | 0 | 5.82e−9 |
| Direct source-first, 14 | 88 | 157 | 3.43e−8 |
| Explicit corners, 14 | 0 | 0 | 5.65e−11 |
| Regularized $J_0$, 14 | 0 | 0 | 8.81e−12 |
| Weak, 14 | 0 | 0 | 8.81e−12 |
| Analytical edges, 14 | 0 | 0 | 1.68e−11 |
| Analytical edges, 12 | 0 | 0 | 6.80e−12 |

The [order sweep](evidence/line-orders.csv) also turns off the parallel shortcut. At order 10 the weak form missed 108 stress components and analytical edges missed two. At order 12 both passed the stress cases, but the weak and regularized rules each missed 12 deck components by a small margin. Analytical edges passed those as well. Once rounding dominates, increasing order need not improve an individual entry.

**Independent NumPy check.** The supplied adaptive evaluator converged on its 11 cases, all 165 deck interactions and 29 of the 33 earlier controls. It stopped at the order limit on four earlier controls and eight extra rotated joints. We record the last-order output separately from the convergence flag. [The separate implementation](line_reference.py) with analytical edges, length derivatives and parity converged on all 217 by order 38. Its largest scaled discrepancy was $3.39\times10^{-12}$. Both require two successive refinements within $2\times10^{-12}(1+|z|)$. [Stress results](evidence/line-reference.csv) · [Deck pairs](evidence/line-reference-pairs.csv)

### Do the differences reach the feed?

With analytical edges at order 12 the [17 fixed-mesh port cases](evidence/line-ports.csv) stayed within $2.58\times10^{-9}$ Ω of the separately integrated impedances. The 27 reactance derivatives stayed within $3.70\times10^{-8}$ Ω/mm for distances and $5.67\times10^{-10}$ Ω/mrad for angles.

The [62 eligible decks](evidence/line-decks.csv) cover 101 actions. Ten decks use the 165 angled near interactions. The largest impedance difference from the earlier hybrid was $3.69\times10^{-9}$ Ω on TEST299. This is a check on the effect of substituting the integral in the same solver. Only the port controls and the [separate TEST299 calculation](evidence/test299.csv) provide independent integration references here.

TEST299 has 299 very short segments over a perfect plane. Assigning the same four corner charges to the other integration axis changed their order of addition. At order 12 that gave 99 nΩ error against the extended-precision impedance. Accumulating smaller terms before the receiver point charges reduced the error to 11 nΩ. This is comparable to the 7 nΩ error of the previous hybrid. The residual is sensitive to the projection onto connected currents.

## Speed at the same accuracy target

The [batch benchmark](evidence/line-angled.jsonl) uses all 165 close nonparallel pairs from the deck runs, extracts them once and then times a scalar contraction $\sum(\Re M+0.5\Im M)$. One reverse pass gives its gradient with respect to twelve shared geometry perturbations. The full component checks above guard against cancellation in that scalar. These timings cover the pair calculation and exclude the linear solve.

| Pair rule | Forward, ms | Forward and reverse, ms |
|---|---:|---:|
| Previous hybrid | 16.87 | 54.28 |
| Weak, differentiate series | 15.02 | 43.19 |
| Weak, analytical slopes | 14.78 | 31.95 |
| Regularized $J_0$, differentiate series | 14.87 | 44.01 |
| Regularized $J_0$, analytical slopes | 15.84 | 36.13 |
| Analytical edges, differentiate series | 15.17 | 43.30 |
| Analytical edges, analytical slopes | 15.48 | 32.21 |
| Analytical edges, analytical slopes, order 12 | 13.12 | 29.18 |

All rows except the last use order 14. Supplying the moment derivatives accounts for a substantial part of the improvement. At order 14 the two weak formulations took almost the same time. Integrating the edges analytically allowed the lower order to meet the same tolerance across this set. The supplied [NumPy timings](../../research/wire_integrals/summary.csv) compare direct and weak integration of one full Jacobian, a different workload.

### Complete antennas

These [end-to-end CPU times](evidence/line-time.jsonl) include geometry, assembly, solve and port reactance. The gradient column includes the forward evaluation and one reverse pass. The helix and TEST299 use two scale parameters, one horizontal and one vertical. Both are checked against their original decks before timing.

| Case | Hybrid forward, ms | Edges 12 forward, ms | Hybrid with gradient, ms | Edges 12 with gradient, ms | Peak MiB with gradient, hybrid / edges 12 |
|---|---:|---:|---:|---:|---:|
| Tilted pair | 8.54 | 8.71 | 27.88 | 21.82 | 289 / 283 |
| Routed feeder | 14.44 | 14.64 | 40.23 | 35.98 | 301 / 299 |
| Tapered helix | 8.63 | 8.37 | 29.26 | 21.80 | 290 / 285 |
| TEST299 | 349.49 | 312.98 | 1,056.91 | 822.83 | 1,304 / 870 |

The improvement is clearest in the gradient. Forward timings can move in either direction. Treat small differences between variants as unresolved. Analytical edges are the preferred trial here because the lower order worked on every tested pair. The plain weak form at order 14 remains the simpler comparison.

These are median CPU times after one warmup, with 13 repetitions for the pair batch and nine for the antennas. Each setting ran in a fresh process on one Intel Core Ultra 5 125H performance core with PyTorch 2.13.0+cpu, float64 and complex128. Peak RSS includes imports, warmup and the deck precheck for the two scale examples. Startup and the precheck are outside the timed loop. The recorded commands used `taskset -c 4` on Linux.

## Scope and reproduction

These comparisons test integration of the chosen kernel on fixed meshes. The `installed` rows in the archived comparison use the earlier field rule, called `field` in the current study scripts. They leave the [passive-bend power discrepancy](README.md#what-remains-unresolved) open. They give no evidence for finite ground, extended kernels, saved systems or second derivatives. The new near rule has no work to do in the [14-element Yagi](evidence/usage.csv), whose nearby elements all qualify for the parallel shortcut.

Run from the checkout root. The two interpreters below can be the same if PyTorch, NumPy and SciPy are installed together. The extended reference requires NumPy long double with at least 64 significand bits. The original CSV reproduction here used Python 3.13 with `math.fma`. Timing files depend on the host.

~~~sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
PY=.venv/bin/python
SCI=.venv-scipy/bin/python
OUT=.build/line-check
mkdir -p "$OUT"
"$SCI" research/wire_integrals/verify.py "$OUT/entries.csv" > "$OUT/summary.csv"
cmp research/wire_integrals/entries.csv "$OUT/entries.csv"
"$SCI" -m experiments.integration.line_reference --inputs > "$OUT/inputs.json"
cmp experiments/integration/evidence/line-inputs.json "$OUT/inputs.json"
"$SCI" -m experiments.integration.line_reference > "$OUT/reference.csv"
"$PY" -m experiments.integration.line_systems --pair-inputs > "$OUT/pairs.json"
"$SCI" -m experiments.integration.line_reference --pairs < "$OUT/pairs.json" > "$OUT/reference-pairs.csv"
"$PY" -m experiments.integration.line_checks > "$OUT/checks.csv"
"$PY" -m experiments.integration.line_checks --orders > "$OUT/orders.csv"
"$PY" -m experiments.integration.line_systems --pairs > "$OUT/pairs.csv"
"$PY" -m experiments.integration.line_systems > "$OUT/ports.csv"
"$PY" -m experiments.integration.line_systems --decks > "$OUT/decks.csv"
"$PY" -m experiments.integration.benchmark --lines angled --repeat 13 > "$OUT/angled.jsonl"
"$PY" -m experiments.integration.benchmark --lines tilted routed helix test299 --repeat 9 > "$OUT/time.jsonl"
make test-galerkin PY="$PY" SCI="$SCI"
~~~

The checkout [tests](../../tests/test_galerkin_line_rules.py) cover both AD modes, fixed-center tilt through exact parallelism, the pointwise line response, the supplied direct Jacobians, the rotated contacts and finite differences of helix impedance. The [separate NumPy tests](../../tests/test_galerkin_edge_reference.py) check convergence and reconcile the actual deck visits with the saved evidence.
