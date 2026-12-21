# How much does propagation in the jacket matter?

At $L/\lambda=0.422578$, replacing only the jacket response by its
electrostatic limit **raises reactance by 0.549 Ω**. The static calculation
keeps the annular end charges and all radial profiles allowed by the
field grid. It gives $+0.500$ Ω against $-0.049$ Ω with Maxwell.
Omitting end charges [lowers reactance by about 0.475 Ω](../endfaces/).
Together these two approximations leave about **+0.075 Ω of error**
before radial and axial discretization.

Use the [wide, short and long dipoles](../axial/README.md) with air
inside the open metal, continuous insulation of relative permittivity
$2.3-j0.01$ and a 1 V peak drive. Measure the error as static jacket
minus full Maxwell. The retarded bare metal operator is identical in
each pair, so this is also the error in the jacket-induced shift.

| Case | Error in Z (mΩ) | Heat error at 1 V | Radial contribution (mΩ) | Axial contribution (mΩ) |
|---|---:|---:|---:|---:|
| Wide | +62.51 + j549.28 | +0.9258% | −22.48 − j110.02 | +84.98 + j659.30 |
| Short | +8.23 + j56.75 | +0.4578% | −1.60 − j7.06 | +9.83 + j63.81 |
| Long | +0.0076 + j0.1210 | +0.0013% | −0.0008 − j0.0078 | +0.0083 + j0.1288 |

## Replace only the jacket response

Start with the [upper meridian](../../field/axial/method.md). For any
axial metal current $I$, prescribe the jump of $q=2\pi r H_\phi$ across
the metal, outside minus inside, leaving the common trace free. Use the
stationary field $q_{e,p}[I]$ for the form

$$
A_{e,p}(u,v)=\int \left(\nabla u\cdot\nabla v/e(r,z)-p^2uv\right)
\frac{dr\,dz}{r}.
$$

Here $e(r,z)$ is $e$ in the shell and one elsewhere. Use $p=k$ with the
usual absorber, or $p=0$ in a larger static domain. The latter keeps
the actual frequency in the source normalization $c=2\pi jk/\eta_0$.
Indeed $(-q_z,q_r)/(2\pi j\omega r)$ is a divergence-free displacement
in each region. The jump fixes the free line charge $-I'/(j\omega)$ and
stationarity at $p=0$ gives the electrostatic field. The dielectric can
polarize on all its faces.

The [calculation](study.py) eliminates the field interior, then the common
trace $U$ in $(U,U+I)$. Denote the resulting matrix by $T_{e,p}$ with

$$
u^T T_{e,p} v = 2 A_{e,p}(q_{e,p}[u],q_{e,p}[v])/c .
$$

Use $F=T_{\epsilon,k}$ for full Maxwell and
$H=T_{1,k}+T_{\epsilon,0}-T_{1,0}$ for the static jacket on the same
radiating tube. Solve with the span average $w$ as source and normalize
the two currents $f,h$ to $w^Tf=w^Th=1$. Re-evaluate $Z_F=f^TFf$ and
$Z_H=h^THh$ from element products with [directional constant
removal](../axial/README.md#numerical-checks) to reduce roundoff.
Heat uses the squared magnitude of the corresponding dielectric
gradient, for $q_{\epsilon,k}[f]/Z_F$ or $q_{\epsilon,0}[h]/Z_H$.

## Which fields contribute?

Symmetry gives $Z_H-Z_F=h^T(H-F)f$. When taking a material difference
at fixed $p$, one may test the dielectric field against the air field.
Changing a test by any zero-jump field leaves the reaction unchanged.
Writing $u_p=q_{1,p}[h]$ and $v_p=q_{\epsilon,p}[f]$ gives

$$
Z_H-Z_F=\frac{2(1/\epsilon-1)}{c}
\int_{\rm shell}\left(\nabla u_0\cdot\nabla v_0
-\nabla u_k\cdot\nabla v_k\right)\frac{dr\,dz}{r}.
$$

The radial electric term uses the $z$ derivatives and the axial term
uses the $r$ derivatives. There is no conjugation. This assignment uses
$h$ on air and $f$ on dielectric consistently. Only the sum is unique.

For the wide tube, the drive plus one metal radius either side contributes
$-100.31+j35.18$ mΩ, the last five radii at the tips
$-31.29-j36.71$ mΩ and the remaining arms **$+194.10+j550.81$ mΩ**.
The dynamic effect extends well away from either edge. The full axial
electric field vanishes on the undriven metal. The electrostatic field
of its time-varying charge alone need not vanish there. The hybrid
imposes the metal equation only after combining the static correction
with the radiating air field.

* Holding the normalized Maxwell metal current fixed gives
  $f^T(H-F)f=62.27+j549.01$ mΩ. Re-solving changes this by just
  0.36 mΩ. Algebraically the additional term is
  $-(h-f)^T H(h-f)$.
* Of the 62.51 mΩ resistance error, 4.68 mΩ is dielectric loss, from
  differencing $2P_{\rm heat}|Z|^2$ at 1 V. The remaining 57.82 mΩ
  is inferred radiation resistance. It includes interference and changes
  in metal current. This experiment cannot assign a separate positive
  radiated power to the jacket.
* These are simulations of straight dipoles at fixed frequencies. They
  cannot predict the cancellation on a bent or stripped antenna.

## Numerical checks

Use the fine wide and short grids and quartic long grid from the
[axial controls](../axial/). For static fields extend the mesh from the
start of the usual absorber with geometric growth 1.6 to a square of
side 20 free-space wavelengths in the upper meridian. Use a natural
outer boundary. Repeat at 10 wavelengths and separately with the middle
wide and short grids and the long edge grid. Both air and jacket use
the same domain for each subtraction.

In the [results](results.csv), the largest movement in the paired
impedance difference stays below 0.00072 mΩ with grid and 0.00069 mΩ
with reach. Individual impedances move up to 0.42 mΩ on changing grid.
The largest change in the heat error is 0.00006 percentage point.
Summing the field contributions agrees with subtracting the stationary
port impedances within 0.00004 mΩ. All original field equations have
relative residuals below $6\times10^{-5}$. These comparisons measure
numerical sensitivity, without bounding the continuum error.

The lossless wide control also gives a large shift,
$+57.82+j550.04$ mΩ. The full reactance is already positive there,
$+1.63$ mΩ on the fine grid. The sign disagreement is specific to the
lossy near-zero example.

[Replay](check.py) needs the standard library. It checks the Maxwell
fields against the saved axial runs, both partitions, the fixed-current
comparison and refinement. Regeneration uses NumPy and PyTorch.

~~~sh
python -S -m experiments.sleeve.dynamic.check
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp)
python -m experiments.sleeve.dynamic.study "$out"
python -S -m experiments.sleeve.dynamic.check "$out"
~~~
