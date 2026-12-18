# Independent check for the parallel pair

At **299.792458 MHz**, the driven conductor sees **0.307822 + j9.300020 Ω**. The far field of the pair carries **1.777571 mW**. Each current alone would produce hundreds of milliwatts. Their fields almost cancel.

This calculation uses the geometry and drive of [parallel_lines.nec](../../benchmarks/models/parallel_lines.nec). Two 0.5 m long open cylindrical sheets of radius 1 mm point along $+x$. Their axes lie at $y=0$, $z=0$ and $z=0.01$ m. Only the lower cylinder has a drive, a 1 V peak excitation uniformly distributed over the middle $0.5/21$ m. The upper cylinder is continuous. Each tube carries azimuthally uniform axial current. We enforce the axial electric boundary condition **averaged around each ring**. A nearby conductor can break azimuthal symmetry, so this is a reference for the averaged equations. Accuracy for real conductors, including proximity effects or end caps, remains open.

## Fields and cancellation

The complex fields below are $r e^{jkr}E$ in volts with the phase origin at the center of the lower tube. The first direction is broadside to both tubes and the separation vector. The second is in the plane of the two conductors.

| θ | φ | θ component | φ component |
| ---: | ---: | ---: | ---: |
| 90° | 90° | 0 | 0.18208234 + j0.27388792 |
| 45° | 0° | −0.11406734 + j0.00737795 | 0 |

The zeros follow from projecting $+x$ onto the polarization directions. The broadside gain relative to accepted power is 0.06424 dBi.

| Integrated term evaluated with the same solved currents | mW |
| --- | ---: |
| Lower conductor alone | 438.025958 |
| Upper conductor alone | 413.817462 |
| Interference | −850.065849 |
| Total after adding complex fields | 1.777571 |
| Work of the lower drive | 1.777571 |

Only **0.209%** of the sum of the two separate field powers remains. Integrating the squared magnitude of the **combined** complex field avoids recovering that small total by subtracting large integrated powers. The interference term is computed separately as a check. An additional check resolves the common and differential radiated powers, 1.088040 and 0.689531 mW respectively. The integrated work and radiated powers agree within $8\times10^{-13}$ relative, both for the total and in each mode across all rows.

## How the reference works

Use the [single-tube spectral basis and self block](reference.md) on both conductors with $x$ as the physical axis. Let $S$ be the self block and $C$ the mutual block. Each ring is averaged once as source and once as observer. Set $h=(0.01/L)\sqrt{|\kappa^2-q^2|}$ with half-length $L=0.25$ m. For these disjoint rings, applying [Graf’s addition theorem](https://dlmf.nist.gov/10.23.E7) twice and [continuing to modified Bessel functions](https://dlmf.nist.gov/10.44.ii) gives the mutual kernel

$$
g_{12}(q)=
\begin{cases}
-jJ_0(s)^2 H_0^{(2)}(h)/4 & q<\kappa,\\
I_0(s)^2 K_0(h)/(2\pi) & q>\kappa.
\end{cases}
$$

Here $s=(0.001/L)\sqrt{|\kappa^2-q^2|}$. The mutual kernel decays exponentially at large $q$. Its quadrature needs no diagonal subtraction. The tests compare the formula to explicit integration over the two ring angles.

Solve $(S+C)c_+=b$ and $(S-C)c_-=b$. The lower and upper currents have coefficients $(c_++c_-)/2$ and $(c_+-c_-)/2$. The round-trip check solves the coupled two-conductor matrix directly at 32 modes per tube. With $Y_\pm=b^Tc_\pm$, the driven impedance is $2/(Y_++Y_-)$ and the modal accepted powers are $\Re(Y_\pm)/4$.

The two modal impedances $1/Y_\pm$ are $179.959+j94.679$ Ω and $0.061053+j4.704465$ Ω. Equal and opposite drives produce much larger currents than equal drives in phase. The ratio $|Y_-|/|Y_+|=43.22$ is the 2-norm condition number of the **two-port admittance matrix** defined by the two identical voltage profiles. This is distinct from the conditioning of any particular current basis.

For each direction, multiply the upper tube’s field by $\exp(jk\,0.01\cos\theta)$ before adding it to the lower field. Integrate over the sphere using 32 Gauss–Legendre points in the direction cosine along $x$ and 32 equally spaced azimuths around $x$. The comparison to single-tube spatial integration in the tests checks the Bessel transform, phase and separate field powers.

## Resolution and reproduction

Use the single `study=reference` row in [pair_reference.csv](evidence/pair_reference.csv). It has 1024 even axial modes per conductor, 2048 unknowns total. The field column below gives the larger relative change in the two nonzero complex polarizations. The power column is the relative change of the combined radiated power.

| Control compared with reference | Absolute ΔZ (Ω) | Relative Δfield | Relative Δpower |
| --- | ---: | ---: | ---: |
| 512 modes per conductor | 4.50e−7 | 7.14e−14 | 1.08e−13 |
| Suppress the leading rim term at 1024 modes | 4.05e−4 | 6.28e−5 | 3.61e−5 |
| Double self cutoff to 32768 | 1.40e−7 | 2.18e−8 | 1.25e−8 |
| Halve mutual cutoff to 1024 | 3.56e−15 | 2.68e−15 | 4.45e−16 |

Changing panel or branch quadrature shifts impedance by less than $5\times10^{-12}$ Ω. Doubling both angular orders shifts total power by less than $10^{-14}$ relative. The strongest sensitivity here is the rim control. Its impedance difference falls from 0.00648 Ω at 256 modes to 0.00162 Ω at 512 and 0.000405 Ω at 1024. A useful comparison resolution covering these final checks is **0.001 Ω and 0.01% in nonzero fields and power**. This is an empirical scale for numerical sensitivity within the assumed model.

From the repository root, a one-thread run takes about 20 seconds in the optional SciPy environment.

```sh
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv-scipy/bin/python -m experiments.galerkin.pair_reference > /tmp/pair_reference.csv
.venv-scipy/bin/python -m unittest tests.test_galerkin_pair_reference
.venv/bin/python -m unittest tests.test_galerkin_pair_reference
```

The default environment audits the committed evidence. The SciPy environment also runs the live mutual-kernel and direct coupled-solve checks.
