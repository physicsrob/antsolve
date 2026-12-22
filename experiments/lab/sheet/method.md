# A surface integral equation for both faces of the coated sheet

[Findings](README.md) · [Operators and solve](solve.py) · [Sweep](study.py)
· [Public comparison](public.py) · [Replay](check.py)

## Where the fields meet

The meridian of the finite dielectric is a closed rectangle. Its inner
wall touches the open metal tube. Air on the axis communicates with the
outside through the open ends. Use one air Green function for all of
that region and a second Green function in the dielectric.

For positive-time phasors $e^{j\omega t}$, walk up the outer cylinder,
inward across the annular end face, then back down the metal. The normal
$\mathbf n=\hat\phi\times\mathbf t$ along this walk points from dielectric
into air. On this boundary represent the physical tangential fields by

$$
q=2\pi r H_\phi,\qquad m=2\pi r E_t/\eta_0 .
$$

The equivalent currents for the air problem are $q\mathbf t/(2\pi r)$
and $\eta_0 m\hat\phi/(2\pi r)$. In the dielectric use both with reversed
sign. This is the [surface equivalence formulation](../../../research/physics/joint.md)
with [electric and magnetic field matching](https://doi.org/10.1029/2003RS002920)
on the cylindrical and annular dielectric faces.

* On these faces share both $q$ and $m$ between materials.
* Along the metal let $q_a$ and $q_d$ differ. On the air side the normal
  points toward the axis. Thus the net axial sheet current is $I=q_d-q_a$.
  At either rim one shared endpoint closes both contours and makes
  $I=0$. Imposing zero on the two individual traces would add a spurious
  boundary condition.
* On the metal set $m=0$ except on the drive. There $E_z=-1/g$,
  $\mathbf t=-\hat z$ and $m=2\pi a/(g\eta_0)$ for $g=2$ mm and
  $a=0.315$ mm. Both faces have the same tangential field. A prescribed
  magnetic equivalent source accounts for that field in each domain.

## The half-jumps at the drive

Let $Z_i$ be the [reaction matrix](../../assembly/feed/operators.py) in
medium $i$, with positive equivalent sources and the principal value on
the surface. Electric rows test the negative tangential electric field.
The jump from the magnetic source is
$E_t^+-E_t^-=\eta_0 m/(2\pi r)$, where $+$ denotes air. The physical
field in air is the average field plus half the jump. The physical field
inside is the negative of its own average plus half the jump because
both equivalent sources reverse. Each must reproduce the prescribed
$E_t$. This gives opposite half-weights in the separate electric tests.

Let $P_i$ gather the free coefficients for each medium and $s$ insert
the prescribed magnetic coefficient. If $w$ tests the uniform voltage
against $q$, the solved equations and output for one volt are

$$
\begin{aligned}
(P_a^T Z_a P_a + P_d^T Z_d P_d)c
 &= \tfrac12(P_d-P_a)^T w
   - P_a^T Z_a s - P_d^T Z_d s,\\
Y &= w^T (P_d-P_a)c .
\end{aligned}
$$

Here the gathers have zero in the prescribed row and $w$ vanishes on
magnetic tests. The two half-jumps cancel on shared rows. When
$\epsilon_r=1$, subtracting the two metal equations also cancels the
common $s$ and all shared currents. The remaining equation is exactly
the direct open-sheet electric equation at the same resolution. It
would be possible to omit the prescribed $s$ and still pass this
transparent-material test.

## Discretization and power

The [ring kernel](../../assembly/feed/method.md#three-dimensional-green-function)
uses $e^{-jkR}/(4\pi R)$ and integrates the static near singularities by
elliptic integrals. The [earlier contour machinery](../../field/jacket/method.md)
provides continuous quadratic $q$ and piecewise linear, discontinuous
$m$. Mirror symmetry makes both scalar traces even. The matrices include
interactions across the centre of the continuous sleeve. There are no
feed disks, terminal volume currents or fictitious inner caps.

The kernel uses a fixed reference wavenumber $K$ in radians per mm.
Scaling every length by $2\pi x/(KL)$ preserves $kL$, current fluxes
and impedance. We retain $\eta_0=376.73$ Ω and $c=299.8$ Mm/s to match
the public convention. The [public runs](public.csv) use the input
arguments from [the earlier sweep](../delta/study.py) at level 2.
The two calculations share the requested abscissas and physical parameters.

| Grid | Panels | Free coefficients | First rim panel (µm) | Axial limit (mm) | Main quadrature order |
|---|---:|---:|---:|---:|---:|
| [Coarse](coarse.csv) | 218 | 437 | 5 | 3.25 | 12 |
| [Higher order](order.csv) | 218 | 437 | 5 | 3.25 | 18 |
| [Smaller rims](rim.csv) | 260 | 521 | 0.2 | 3.25 | 12 |
| [Fine](fine.csv) | 428 | 857 | 0.2 | 1.6 | 16 |
| [Resonance bracket](close.csv) | 600 | 1201 | 0.01 | 1.2 | 18 |

At $x=0.422578$ increasing only the quadrature order changes $Y$ by
$4.6\times10^{-7}$ mS. Reducing just the first panel length at the
corners and drive boundaries changes it by 0.0001695 mS. This suggests
where refinement helps in this example.

For peak phasors, compare $\mathrm{Re}(Y)/2$ to an independent
24-direction Gauss integral in $\cos\theta$ of the radiated field from
the air equivalents. Their azimuthal transforms use $J_0$ and $J_1$.
The outgoing radiation of the interior equivalents in an infinite
medium of the same permittivity should vanish. Its maximum on the fine
mesh is $6.4\times10^{-13}$ of accepted power. Finally integrate

$$
\frac{\eta_0}{4\pi}\int\mathrm{Re}(q^*m)\frac{ds}{r}
$$

on the entire annulus. With $q_d$ the result should vanish in the
lossless material. With $q_a$ it should equal minus the accepted power.
Their difference follows algebraically from the definition of $Y$.
The CSV columns report residuals divided by accepted power.

## A source error the air control misses

The [negative control](test_sheet.py) deliberately sets $s=0$ while
retaining the two half-jump right-hand sides. On the coarse grid the
transparent reduction still passes within $3\times10^{-14}$ mS. At
$x=0.422578$ with the actual dielectric it gives $11.766-j2.686$ mS
and radiates only 36.1% of the power inferred from the nominal input.
The correctly driven solution on that grid gives $17.010-j0.0004$ mS
and balances to 7.6 parts per million. The same test file checks the
voltage average and charge sampling on a prescribed quadratic current.

## An independent local field check

A sharp edge can concentrate field while carrying finite charge. At
distances $d$ much smaller than both the metal radius and the wavelength,
the leading potential near the rim solves a local electrostatic problem.
For the relation to the Maxwell field, see [Costabel, Dauge and Nicaise,
§6](https://perso.univ-rennes1.fr/martin.costabel/publis/CoDaNi_max.pdf#page=17).
The following exponent is for this geometry.

Cut the meridian at the metal ray, with polar angle $0$ on one face and
$2\pi$ on the other. The dielectric fills the first $\pi/2$ and air the
remaining $3\pi/2$. Take the potential relative to the metal to be
$A d^\nu\sin(\nu\theta)$ in dielectric and
$B d^\nu\sin(\nu(2\pi-\theta))$ in air. Continuity of potential and
normal displacement at the interface gives

$$
\epsilon_r\cot(\nu\pi/2)+\cot(3\nu\pi/2)=0,
\qquad
\nu_1=\frac{2}{\pi}\arctan\sqrt{\frac{3\epsilon_r+1}{\epsilon_r+3}} .
$$

The leading surface charge density scales as $d^{\nu_1-1}$. Its
integral over the last $d$ of metal scales as $d^{\nu_1}$. The field
singularity is weaker when the dielectric touches the rim. This result
determines a local exponent. The full solution supplies its amplitude.

The next mode has $\nu=1$, a regular field. We first measured raw
logarithmic slopes of $|Q(d)|$ on the [computed metal vertices](edge.csv).
The coated slopes remained above the asymptotic prediction. To isolate
the leading mode, we then used $|Q(d)|=C d^{\nu_1}+D d+\cdots$.
Subtracting $|Q|/d$ at two depths removes $D$. The ratio of two such
differences for the first, middle and last nodes in a decade removes
$C$ as well. [Replay](check.py) finds the power giving that ratio.

| Surface | Leading power | Raw slope at 0.1–1 µm | Regular term removed | Same check at 1–10 µm |
|---|---:|---:|---:|---:|
| Bare | 0.50000 | 0.50015 | 0.50035 | 0.49978 |
| Coated | 0.56311 | 0.57114 | 0.56346 | 0.56313 |

[These two meshes](edge.py) use the coarse axial spacing, growth factor
1.6 and order 14. Reducing the first rim panel from 20 to 2 nm brings
the coated estimate after subtraction from 0.56803 to 0.56346 in the
innermost decade. The tiny panels test the ideal mathematical edge.
Actual wire ends have a shape and finite curvature that would need
separate measurements.

## Replay

Run these commands from the project root. The first command checks
committed data using the standard library. The integral calculations
need NumPy and SciPy. The public comparison needs Antsolve's usual runtime.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python3 -m experiments.lab.sheet.check
python3 -m unittest experiments.lab.sheet.test_sheet
python3 -m experiments.lab.sheet.study coarse order rim fine close markers
python3 -m experiments.lab.sheet.edge
python3 -m experiments.lab.sheet.public
python3 -m experiments.lab.sheet.public --markers
python3 -m experiments.lab.sheet.check
```

The study, edge and public commands regenerate the corresponding CSVs.
The first five matched-frequency cases include the dielectric and the
bare comparison. Three additional marker frequencies use the fine grid
and the public jacketed model. They were selected after the first
comparison to sample the low side and the point at which the two
published renderings differ most visibly. No material parameters,
dimensions or drive weights were adjusted against a measured curve.
