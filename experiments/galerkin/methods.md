# Methods and reproduction

[Results and decisions](README.md) · [Protocol](protocol.md) · [Research background](../../compatibility/validation/mesh/formulation.md)

The `galerkin` rows in this study use the original research [field integral](sinusoidal.py). See the [wire integration comparison](../integration/paths.md) for the current package implementation.

## Reproduce the comparisons

Run from the repository root. The spatial calculations need NumPy and CPU PyTorch. The independent spectral references need NumPy and SciPy. Both sets of dependencies can coexist in one interpreter. The commands below use the two local environments. Only the optional figure uses Matplotlib.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
py=.venv/bin/python
sci=.venv-scipy/bin/python
make test-galerkin PY="$py" SCI="$sci"
"$py" -m experiments.galerkin.compare
out=$(mktemp -d)
"$py" -m experiments.galerkin.compare --errors > "$out/errors.csv"
echo "$out"
```

The first comparison prints the seven-frequency screen from the committed tables. The second writes signed R, X, field component and gain differences, plus magnitudes of impedance and complex field errors for the 646 straight-wire rows with corresponding references. The tests include small live solves and recheck the saved tables. They skip the optional spectral computations when SciPy is unavailable. The second test command inside the Make target runs the spectral tests in `SCI`.

To repeat all numerical calculations, continue in the same shell. Four single-threaded workers handle independent cases in the three largest spatial runs. Remove `--jobs 4` for serial execution. The remaining commands use one numerical thread each. The full set can take several minutes.

```sh
for name in primary graded quadrature
do
    "$py" -m experiments.galerkin.run --study "$name" --jobs 4 > "$out/$name.csv"
done
for name in reference pair_reference
do
    "$sci" -m "experiments.galerkin.$name" > "$out/$name.csv"
done
"$sci" -m experiments.galerkin.sensitivity --reference > "$out/length_reference.csv"
"$py" -m experiments.galerkin.sensitivity > "$out/sensitivity.csv"
for name in probes integrated work tips cost
do
    "$py" -m experiments.galerkin.checks "$name" > "$out/$name.csv"
done
"$py" -m experiments.galerkin.rims > "$out/rims.csv"
"$py" -m experiments.galerkin.flux > "$out/flux.csv"
"$py" -m experiments.galerkin.flux --moves > "$out/flux_moves.csv"
"$py" -m experiments.galerkin.compare --evidence "$out"
"$py" -m experiments.galerkin.compare --evidence "$out" --errors > "$out/repeated-errors.csv"
"$sci" -m experiments.galerkin.figure "$out/mesh.png"
```

The rim study uses the archived spectral target when reporting differences. Its solves are independent of the target. The figure reads the archived primary, reference and flux tables. The two `compare --evidence` commands read the new tables. A clean local checkout at `d689056` reproduced all 14 numerical CSVs (1,940 data rows) byte for byte with five spatial workers. The [29 timing rows](evidence/cost.csv) are separate measurements. Different machines and math libraries can change the last digits.

## Geometry and annotation

[meshes.py](meshes.py) uses the existing [drive controls](../../compatibility/validation/mesh/drive.md) and explicit [doublet](../../compatibility/validation/ladder.py). Every row represents a single lossless, free-space solve on perfectly conducting wires of radius 1 mm. Applied peak voltages are real, proportional to driven length and total 1 V. The center of the source stays fixed.

| `case` | Meaning of `count` | What changes |
| --- | --- | --- |
| `dipole` | Passive segments on **each** arm | Frequency, arm count, drive pieces, one cut moved at each end of the drive or tip |
| `half`, `bend`, `parallel_lines`, `doublet` | Subdivision factor on the benchmark | Passive segments subdivided alone or with the drive. On the parallel pair the passive wire's central interval follows the drive mesh too. |
| `feeder50`, `feeder100` | Subdivision factor on the 2 m passive intervals | Spacing in mm is in the name. The single drive spans the pair at the shack. |
| `graded`, `pair` | Passive segments on **each** arm of one or both wires | Quadratic grading toward both tips, its reversal toward the drive, and uniform controls |

`parts` counts subdivisions of the driven interval. The [bend](../../benchmarks/models/bend.nec) uses 25 mm ending at the corner. The dipole and [parallel pair](../../benchmarks/models/parallel_lines.nec) use 0.5/21 m. The doublet bridge is 50 or 100 mm. Changing the spacing changes the physical antenna.

For `drive` and `tip` in the original dipole study replace the nearest two passive lengths $[h,h]$ by $[h/2,3h/2]$, measuring outward from the named feature. On the doublet, `shack` moves the first cut on both lines. `arms` moves the last line cut and first arm cut on both sides, and `both` combines them. In the grading study `tips` and `drive` redistribute the whole passive span. Several uniform rows repeat the physical geometry of another control. Counts of numerical runs are never counts of independent validation models.

## What was solved?

Take time dependence $e^{j\omega t}$. In units of wavelengths, use $k=6.283185308$, $\eta=376.73$ Ω and $\lambda=299.8/f_{\rm MHz}$ metres. The [historical conventions](../../docs/numerics.md) have separate constants for several field operations. For the controlled calculations use mathematical $\pi$ in $4\pi$ and the same $k,\eta$ throughout.

[run.py](run.py) uses `legacy` for the original `Plan.solve` and `center` for an accurate point test of the reduced equation with the same trial currents. Across all 140 matched rows, the maximum relative change in work-port impedance between these two was below 0.0068%. The latter and `galerkin` share the entire source calculation in [sinusoidal.py](sinusoidal.py). Both reuse the historical basis, including its end-current approximation. Neither uses the historical large-distance cutoff.

For observation coordinate $s$ on segment $i$, source coordinate $t$ on $j$ and common radius $a$, let $G=e^{-jkR}/R$ and $R^2=|\mathbf r_i(s)-\mathbf r_j(t)|^2+a^2$. The projected operator is

$$
(\mathcal A I)_i(s)=-\lambda E_{i,\parallel}(s)
=\frac{j\eta}{4\pi k}
\sum_j \int_j I_j(t)
 \left[k^2(\mathbf u_i\cdot\mathbf u_j)G-\partial_s\partial_t G\right]\,dt .
$$

The right-hand side is $V_i/h_i$ on a segment of length $h_i$ in wavelengths. Center testing evaluates this equation at $s=0$. Galerkin testing integrates both sides against each conjugate trial function. The trial functions remain real for these models. The latter system is complex symmetric to quadrature accuracy. The code does not symmetrize the resulting sinusoidal matrix.

Use the same functions $A+B\sin kt+C\cos kt$ in both tests. We rescale each column by its center value and internally evaluate the expansion as $(A+C)+B\sin kt-2C\sin^2(kt/2)$. Analytic endpoint terms evaluate the sine and cosine contributions, retaining the free-tip terms. The remaining source integral of $G$ separates $1/R$, $R$, $R^3$ and $R^5$ in the real part and integrates those terms analytically. The bounded remainder uses eight Gauss points. For the observer, measure distance from either edge as $a\sinh u$ to the midpoint. Split into panels of width at most 2.4 in $u$, with twelve Gauss points per panel. The [direct dyadic check](../../tests/test_galerkin_sinusoidal.py) tests axial and transverse interactions off center, including the 2 m intervals on 1 mm wire.

* [Linear Galerkin](rooftop.md) (`linear`) integrates the weak equation for continuous piecewise-linear currents vanishing at open ends. One unknown lives at each joint. It handles these bends and wires with two segments at a joint.
* [Cylindrical interactions](cylinder.md) (`tube`) average the Green function over both circumferences and use the same linear current functions. The implementation is limited to parallel axes with touching ends or separated wires. `reduced` in the quadrature check uses this second integration scheme with the reduced kernel to cross-check `linear`.
* [Sinusoidal rim controls](rims.md) separately remove the tip value and enforce exact continuity of value and slope. `zero_tube` uses that common trial space for the straight cylinder. The original NEC basis can leave nonzero end current. Terminating such a current abruptly introduces concentrated rim charge in a cylindrical model.
* Independent [dipole](reference.md) and [parallel-pair](pair_reference.md) calculations use global axial modes in wavenumber space. They share the open-cylinder and drive assumptions. They provide evidence about solving that mathematical problem. They cannot validate the approximation of a practical feed, the metal at a bend or the missing azimuthal current modes.

## Measurement and uncertainty

[observe.py](observe.py) computes two currents. With total voltage 1 V, the work current is the voltage-weighted mean $I_w=\sum_i V_i^*\bar I_i$ in numerical SI units. For the sinusoidal expansion $\bar I_i=A_i+C_i\sin(kh_i/2)/(kh_i/2)$. The center reading substitutes $A_i+C_i$. Both readings coincide on linear functions. The main columns give $Z=1/I_w$ and $P_{\rm acc}=\Re I_w/2$. The `center_` columns preserve the historical sampling convention, independent of which test produced the solution.

For direction $\mathbf n$, directly Fourier-integrate each current against $e^{jk\mathbf n\cdot\mathbf r}$. Multiply the vector sum by $-j\eta k/(4\pi)$ and project onto both transverse unit vectors. On a tube each axial moment includes $J_0(ka\sqrt{1-(\mathbf n\cdot\mathbf u)^2})$, the phase average over a ring. The field columns store signed real and imaginary parts of $r e^{jkr} E$ in volts. Use $(\theta,\phi)=(90°,0°)$ on the dipole and $(90°,90°)$ elsewhere. The second direction is $(45°,0°)$ everywhere. Angles are polar angle from $+z$ and azimuth from $+x$.

Integrate the sum of squared field magnitudes over the sphere divided by $2\eta$ to get watts. Gain uses $4\pi$ times the local radiation intensity divided by accepted power. `defect_pp` is $100(P_{\rm rad}/P_{\rm acc}-1)$ in percentage points. The reduced kernel and filament radiation integral have a small systematic [operator difference](../../compatibility/validation/mesh/theory.md). A perfect solution of the reduced equation can retain that difference.

| Evidence | Checks |
| --- | --- |
| [Primary](evidence/primary.csv) · [Grading](evidence/graded.csv) | 654 and 176 rows. Doubling the 12 polar by 24 azimuthal sphere rule changed integrated power by less than $3.6\times10^{-13}$ of input. `solve_rel` is the equation residual divided by the drive norm. `condition` is the 2-norm condition number of the actual matrix in its own scaling. |
| [Higher quadrature](evidence/quadrature.csv) | 131 checks. Source and observer orders 12 and 18, linear panel order 18, cylinder order 24. The largest change was below $1.6\times10^{-7}$ Ω within a method and $2.6\times10^{-7}$ Ω across the two linear reduced integrations. |
| [Independent work](evidence/work.csv) | The [direct field integral](../../compatibility/validation/mesh/theory.py) gives $P_{\rm rad}-P_{\rm acc}$ as the operator difference plus residual work. For the coarse 5 cm case the center residual was 71.141 µW. The absolute Galerkin residual was below $10^{-12}$ W for all five checks at both orders. |
| [Quarter points](evidence/probes.csv) · [Full length](evidence/integrated.csv) | The [off-center field](probes.md) is the signed residual, including the drive. Weight by length before taking an RMS. For seven meshes we repeated the integral with $d/h=\sinh(Ut)/(2\sinh U)$ from either edge, $U=\max_i\operatorname{asinh}(h_i/(2a))$, $0<t<1$. Ten versus twenty nodes per panel changed RMS by less than $5\times10^{-9}$ V/m. |
| [Tip profiles](evidence/tips.csv) | The first nine joint currents on the driven wire from its lower-coordinate tip. `peak_endpoint_a` includes all the joints in both conductors for a pair. The center samples can miss alternating currents. |
| [Local flux](flux.md) | Exterior electric and magnetic fields, power through displaced box boundaries, strip integrals between boxes and a fixed-count change at the upper bends. |
| [Derivatives and cost](sensitivity.md) | Central differences at two steps and separate changes to the cuts. CPU time per solve after warm-up. |

These are empirical numerical checks. They neither set solver tolerances for production nor supply experimental uncertainty for a physical antenna.
