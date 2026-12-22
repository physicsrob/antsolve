# Tangential field between test locations

[probes.residual](probes.py) evaluates the axial electric field left after adding the impressed field to the field of a supplied current. It samples both sides of every segment center, at displacements $-h/4$ and $+h/4$ by default. A large value identifies a local boundary condition error in the chosen equation. It can coexist with a small error in global power or the Galerkin equations.

```python
from compatibility.validation.mesh.fixtures import cases
from experiments.galerkin import probes, rooftop
from antsolve.kernels import Plan

plan = Plan(cases()["bend"])
g = plan.geometry()
legacy = probes.residual(plan, g, abc=plan.solve(g)[-1])
linear = probes.residual(plan, g, endpoints=rooftop.solve(plan, g).endpoints)
```

Each result is a NumPy complex128 array of shape `(segments, 2)` in V/m, in each segment's local direction. Use `fraction=0` for two identical center readings. Keep the fraction below 0.5 to avoid endpoints. Probes follow the cuts. For comparisons between meshes, record the physical locations and the driven interval. Short segments near a drive or a joint can produce large samples. Two samples per segment can miss a peak.

## Independent field integral

Use the unbatched free-space geometry, unloaded wires and one common radius $a$. Work in wavelengths. For source tangent $u$ and test tangent $v$, write the displacement from source midpoint to probe as $zu+p$, where $p$ is perpendicular to $u$. Define $c=u\cdot v$, $b=p\cdot v$, $x=t-z$ for source coordinate $t$, $G=e^{-\mathrm j kR}/R$ and $d=G'(R)/R$. The reduced kernel uses $R^2=x^2+|p|^2+a^2$ at every separation. It applies the same integral beyond the historical distance cutoff.

Integrating the axial second derivative by parts twice gives each source contribution

$$
F=c\int (k^2 I+I'')G\,dt
 + b\int I' d\,dt
 + \left[I(cx-b)d-cI'G\right]_{-h/2}^{h/2}.
$$

This retains endpoint terms even for a discontinuous trial current. For `abc`, a constant plus sine and cosine, $k^2 I+I''$ reduces to $k^2$ times the constant coefficient. For `endpoints` the second derivative vanishes within a segment. Integrate $xG$ using $x\,dt=R\,dR$ and the other moments using $x=\rho\sinh s$, where $\rho^2=R^2-x^2$. Then $dt/R=ds$. With segment voltage $V_i$ and wavelength $\lambda$ in metres the signed residual is

$$
r_i=\frac{1}{\lambda}
\left(\frac{V_i}{h_i}-\frac{\mathrm j\eta}{4\pi k}\sum_j F_{ij}\right).
$$

## Ring average

Use `tube=True` with linear endpoint currents on collinear or parallel axes separated by at least four radii when distinct. The average covers the source and observer circumferences. For a ring pair on the same axis, $\rho=2a\sin\theta$ with $\theta$ uniform on $[0,\pi/2]$. When the probe lies inside the source span, the scalar integral contains $-2\log(\rho/a)$. Removing this term before quadrature preserves the integral because its exact angular average vanishes. For separated axes the chord has the same length distribution and an independent, uniform bearing. Combine it with the axis displacement to get $\rho$.

The default `order=16` controls Gauss integration and the angular rules. Increase it to check convergence for a new geometry. The [tests](../../tests/test_galerkin_probes.py) compare against the direct dyadic, independent sampling of both rings, static limits, static subtraction at finite frequency, and the integrated residual against a bend rooftop. Run `OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 .venv/bin/python -m unittest tests.test_galerkin_probes`.
