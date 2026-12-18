# Two kernels with the same rooftop currents

The [mesh experiment](../../compatibility/validation/mesh/formulation.md) asks how much of the result comes from the kernel. Both controls in [cylinder.py](cylinder.py) use the same trial and test functions, physical drive interval, subdivisions and tip condition. Comparing either directly with NEC-2 also changes the basis, the end treatment and how the field is tested.

These are research controls for unloaded, electrically thin, straight wires of common radius $a$ in free space. On the tube we allow only axial current, uniform around each circumference. This restriction excludes azimuthal redistribution due to nearby conductors. We also omit end caps, a physical connector and the surface of a bend or junction. Separate parallel axes must be at least $4a$ apart for the angular quadrature used here. No claim about a bent feed line follows from these straight-wire controls.

## Reaction and port

Use peak phasors with $e^{j\omega t}$ time dependence. Coordinates in `Plan.geometry()` are in wavelengths. Set $k$ to `NEC2.two_pi` and $\eta$ to `NEC2.eta`. Let $f_{ip}$ be the linear shape on segment $i$ that equals one at endpoint $p$ and zero at the other endpoint. The tangent $\mathbf t_i$ and derivative follow the segment's local direction. Integration by parts of the scalar potential gives the reaction in ohms

$$
Z_{ip,jq} = \frac{j\eta}{4\pi k}
\int_i\int_j
\left[k^2 (\mathbf t_i\cdot\mathbf t_j) f_{ip}(s) f_{jq}(s')
- f'_{ip}(s) f'_{jq}(s')\right] H(s,s')\,ds'\,ds.
$$

`blocks(g, kernel=..., order=16)` returns these entries as `[i, j, p, q]` with endpoint order start, end. The boundary terms cancel **after** assembling continuous rooftop currents, with current zero at each open tip. An isolated segment has no remaining degree of freedom. Each joined endpoint has one unknown whose sign refers to the first segment's axis. Reversing a segment reverses its local current sign and swaps endpoints.

`solve(plan, g, kernel=..., order=16)` projects the blocks onto these joint unknowns using `plan.conn`. It returns the joint matrix, impressed voltage vector `rhs`, joint currents `coeff`, local endpoint currents `endpoints`, segment means `mean` and the work-conjugate `feed_current`. A drive of $V_i$ volts on a segment of length $h_i$ has constant impressed field $V_i/h_i$, giving $V_i/2$ at each local test endpoint. Use nonnegative in-phase voltages totaling 1 V. To preserve a uniform impressed field under subdivision, allocate volts in proportion to driven lengths. Then

$$
I_{\rm feed} = \sum_i (V_i / 1\,\mathrm V)^* \frac{I_{i0} + I_{i1}}{2},
\qquad
Z_{\rm in} = 1\,\mathrm V / I_{\rm feed}.
$$

## Ring average and singularity

Write $z$ for signed axial separation and $d$ for axis separation. In `reduced`, $H=e^{-jkR}/R$ with $R^2=z^2+d^2+a^2$. In `tube`, $H$ is the average of $e^{-jkR}/R$ over independent source and test azimuths. On a common axis the relative angle alone determines the chord $b=2a\sin(\phi/2)$, with $\phi$ uniform on $[0,\pi]$. Then $R^2=z^2+b^2$. With separate axes the chord also has independent uniform orientation, so add $d^2+2db\cos\beta$ with $\beta$ uniform on $[0,\pi]$.

Near the common-axis singularity we split off $1/R$. With $A=\sqrt{z^2+4a^2}$, its mean is

$$
\left\langle \frac{1}{R} \right\rangle =
\frac{1}{A\,\mathrm{AGM}(1,|z|/A)}
\sim \frac{1}{\pi a}\log\frac{8a}{|z|}.
$$

This follows from the [arithmetic-geometric mean integral](https://dlmf.nist.gov/19.8.E4) and the [elliptic integral expansion](https://dlmf.nist.gov/19.12.E1). The code uses the complementary modulus $|z|/A$ directly. For $|z|<2a$, it integrates the bounded remainder using $\phi=\pi t^2$ and twice the requested Gauss order, writing $\cos(kR)-1$ as $-2\sin^2(kR/2)$. Smooth angular averages use equally spaced midpoints with fewer nodes at larger separation. These node counts are quadrature choices. Recheck convergence when changing scale or frequency.

## Integrating both segments

Orient both intervals along a common positive axis before applying the sign and endpoint permutations. At fixed difference $z$, slide the source interval by $z$ and find its overlap with the test interval. Let $L$ be the overlap length and $m$ its midpoint. The product of two linear shapes integrates exactly over the overlap to

$$
L \left[f_{ip}(m) f_{jq}(m-z) + \frac{L^2}{12} f'_{ip} f'_{jq}\right].
$$

The derivative product integrates to $L f'_{ip} f'_{jq}$. This leaves a one-dimensional integral against $H(z)$. The overlap grows, stays constant and shrinks on pieces of widths $\min(h_i,h_j)$, $|h_i-h_j|$ and $\min(h_i,h_j)$. We split at zero and integrate outward in bands that double in distance. At a logarithmic endpoint the innermost band spans at most $a/8$ and uses $|z|=z_{\max}t^8$. Gauss nodes remain off the singularity even on a self interaction.

Only quadrature tables are cached. Geometry, reaction and solve use PyTorch double precision. Derivatives assume a fixed contact graph, common radius and parallel axes. Quadrature panel counts and angular orders are discrete. The [tests](../../tests/test_galerkin_cylinder.py) compare autograd with finite differences for size, radius, spacing and axial shifts at aligned edges.

## Numerical checks

Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python -m unittest tests.test_galerkin_cylinder` from the repository root. The independent checks include

- Integrating the static self term axially first using antiderivatives for moments of orders 0, 1 and 3. For the logarithmic term the chord average of $\log b$ is $\log a$. The test covers $h/a$ of 0.2, 24 and 20,000.
- Direct quadrature over both original axial coordinates and both azimuths at $d=4a$, with unequal, oppositely directed segments.
- Reproducing the coarse reaction by interpolating the same linear functions over unequal children.
- Checking radiation resistance for a single triangular current against an independent angular integral of its Fourier transform.

For the original [mesh fixtures](../../compatibility/validation/mesh/fixtures.py), increasing order from 16 to 24 changed each of these input impedances by less than $3\times10^{-11}$ Ω in the CPU run. Values here use the supplied mesh and drive.

| Fixture | Reduced, Ω | Tube, Ω |
| --- | ---: | ---: |
| half | 83.406917 + j45.609591 | 83.348051 + j45.408973 |
| parallel_lines | 0.225097 + j6.818577 | 0.217485 + j6.564485 |
| yagi | 31.017542 + j44.476804 | 31.078558 + j44.182442 |

For tube radiation multiply the axial far-field amplitude by $J_0(ka\sin\theta)$, where $\theta$ is measured from the axis. The factor is the Fourier transform of each uniform ring. For the reduced control a line far field omits that factor and the softened reaction has its own approximation error. A tube solution can balance integrated power to numerical precision while its impedance is still mesh dependent. These checks establish quadrature consistency and leave physical accuracy to independent surface solutions or measurements with a specified feed.
