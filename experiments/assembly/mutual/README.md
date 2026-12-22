# A round conductor beside another body

These checks fix the current basis and change only the integration. They
cover two detached tubes, a tube and a sheet, and a tube beside a dielectric
boundary. The [assembler](../../../antsolve/solvers/joint/mixed.py) returns
the reaction to electric current on the tube. A dielectric target also tests
the magnetic field.

The table gives relative Frobenius differences in the full matrices.
Each slope entry takes the worst of the three Cartesian directions.
The default integration order is six.

| Comparison | Field | Matrix | Slope |
| --- | --- | ---: | ---: |
| Opposite straight axes, direct fields | E | 1.02e−12 | 5.31e−10 |
| Bend and tetrahedron, direct fields | E | 4.76e−10 | 8.94e−10 |
| Bend and tetrahedron, direct fields | H | 1.43e−10 | 9.17e−10 |
| Close pair, order 6 vs 10 | E | 1.40e−12 | 1.26e−10 |
| Support and leg, order 6 vs 10 | E | 8.77e−12 | 1.82e−10 |
| Dipole and cube, order 6 vs 9 | E | 3.71e−8 | 9.40e−8 |
| Dipole and cube, order 6 vs 9 | H | 2.38e−8 | 1.97e−7 |

Reintegrating the close pair and the support in reverse order changed
the matrices and signed slopes by less than 9e−16 relative.

## Geometry and signs

The free-space Green function is $G=\exp(-ikr)/(4\pi r)$ with peak phasors
and $\exp(+i\omega t)$ time dependence. With $d=x-y$ directed from source
to test point, the electric block in ohms is

$$
L=i\eta k\int\!\int G\left(J_t\cdot J_s-
\frac{\nabla_s\cdot J_t}{k}\frac{\nabla_s\cdot J_s}{k}\right)dS_t dS_s.
$$

The magnetic rows test $-\eta H$, giving the integrand
$\eta J_s\cdot(\nabla G\times J_t)$. Swapping a source and test uses an
ordinary transpose for electric rows. The dual electric reaction to a
magnetic source reverses the sign of the transposed magnetic rows.
Translations in metres apply to the target relative to the source.
Exchanging the bodies therefore adds a minus sign to the slope.
Differentiating the kernels at fixed surface coordinates replaces $G$ by
its gradient and $\nabla G$ by its Hessian.

For straight parallel tubes the Green function at any angular pair
depends on just one axial separation. At fixed separation, integrating
the two axial basis polynomials over their overlap is exact through
fourth degree. The remaining axial quadrature first splits at the ends
of each overlap and zero, then limits step size by the air gap, axial
separation and wavelength. The signed overlap also handles opposite
orientations. For bends and skew axes the kernel subdivides both panels
as needed and retains the swept-surface metric.

[Periodic angular quadrature](../../../antsolve/solvers/joint/_separated.hpp)
uses the distance to a complex singularity to select the number of
points. For a source point at cylindrical coordinates $(\rho,0,z)$
relative to a ring of radius $a$, the squared distance
$a^2+\rho^2+z^2-2a\rho\cos\phi$ first vanishes at
$|\Im\phi|=2\operatorname{asinh}(\sqrt{(\rho-a)^2+z^2}/(2\sqrt{a\rho}))$.
Enclosing the other ring in a ball and cylinder gives a conservative
lower bound on this imaginary angle. The additional phase bound
$|J_l(ka)|\le (ka/2)^l/l!$ protects electrically thick rings even
thousands of radii apart. Triangle tests bisect the longest edge,
keeping the basis tied to the original triangle.

The sampling rules are estimates. Refine the quadrature when checking
small differences, especially across a change in the subdivision
pattern. The solver raises an error when a ring needs more than
384 nodes or the axial subdivision exceeds its depth or work cap.

## How to check

From the repository root, run

```sh
python -m unittest tests.joint.test_mutual
python -m experiments.assembly.mutual.study
python -m experiments.assembly.mutual.compare
```

The last command alone replays [saved norms](checks.csv) with the standard
library. The direct tests integrate the strong electric dyad and curl
against vector currents on independent grids. They share the mapping of
unknowns to physical current coefficients. The study differentiates this
direct reference by centered differences and compares the full matrices
for each translation axis separately.

An additional [energy test](../../../tests/joint/test_mutual.py) integrates
the interference between the two radiated fields over a sphere. For real
basis currents this recovers the off-diagonal Hermitian blocks
$\operatorname{Re} L$ and $i\operatorname{Im}(-K)$. Multiplying the
integrand by $-ik\hat{r}$ gives the corresponding translation slopes.
All eight component checks pass at a relative tolerance of 1e−7.

The close pair is 40 mm long with a 0.2 mm air gap, three axial panels
and angular order seven. The support test places a 12 m long, 20 mm
diameter tube 50 mm from a 14 m long, 2 mm diameter leg. The cube is
80 mm wide and centered at (−75, 25, 155) mm beside a 500 mm dipole.
These deliberately coarse examples isolate interactions at fixed mesh.
No feed impedance or spacing decision follows from these checks alone.
