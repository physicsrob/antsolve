# A staggered grid in a meridian plane

Let $Q=2\pi rH_\phi$ with time dependence $\exp(j\omega t)$.
In source-free air the equation is

$$
\nabla\cdot(r^{-1}\nabla Q)+ k^2 r^{-1}Q=0
$$

in the $(r,z)$ plane. The pin, cap and flange have zero normal
derivative. At the axis, regularity gives $Q=O(r^2)$.

[The frequency-domain solve](yee.py) places $Q$ at cell centres. The
electric fields live on the intervening faces. Integrating each cell
gives a diagonal mass $\Delta r\,\Delta z/r_c$. A face shared by
neighbours $i,j$ contributes $g(Q_i-Q_j)$ to row $i$. On a radial face
$g=\Delta z/(r_f d_r)$ and on an axial face
$g=\Delta r/(r_c d_z)$, using centre spacings $d$. At the first radial
cell above the end, the axis term is $2\Delta z Q/r_c^2$. A closer
radiation boundary starts at 93.75 mm from the origin on both axes.
A second check moves each boundary to 125 mm. Over the next 50 mm
the imaginary part of the coordinate decreases cubically to −150 mm.
These absorption layers use the same flux stencil in stretched coordinates.

## Exact termination of the discrete cable

On the radial cells of the coax aperture solve the one-dimensional
symmetric stiffness and mass eigenproblem with reflecting conductor
walls and weights $w_i=\Delta r_i/r_i$. For a transverse eigenvalue
$\mu^2$, the axial sample ratio $t$ going into the cable satisfies

$$
t+t^{-1}=2+(\mu^2-k^2)\Delta z^2.
$$

Take the root with negative imaginary part for the propagating mode
and the decaying root for higher modes. The first eigenvector is
constant with $\mu=0$. Let $p=\sqrt{t_0}$ be its outgoing half step.
For unit incident current at the aperture, the samples just above
and below it are $p-\Gamma/p$ and $1/p-\Gamma p$. Thus eliminating
the lower half-space adds a modal flux proportional to
$(1-t)/\Delta z$ and an incident term $(1/p-p^3)/\Delta z$. Read
the voltage reflection as $\Gamma=p(p-\langle Q\rangle_w)$ from the
upper sample. The sign of the reflected current is opposite to that
of the reflected voltage.

The outward flux across a surface of faces inside the absorbing layer
is the sum of $-g\operatorname{Im}(Q_i^* Q_j)$ from inside to outside.
Divide by $-\operatorname{Im}(t_0)\sum w_i/\Delta z$ and compare with
$1-|\Gamma|^2$. This checks the discrete power budget. All grids
use continuous time. No transient decay, time step or port monitor
is involved.

[The frequency search](study.py) fits three points to squared reflection
magnitude, centres a smaller triplet on the minimum and repeats. The
half-widths are 40, 4 and 0.2 MHz. The final minimum must be bracketed.
[The replay](check.py) checks the sampling sequence and computes each
minimum separately from the recorded complex numbers. The quoted depth
uses the central sample of the last triplet.

## Electrostatic control

[The static solve](static.py) puts voltage at the grid vertices.
Hold all nodes inside the metal at 1 V, set the outer cylindrical
wall and lid to zero and reflect at the midplane. Use the flux
coefficients $2\pi\epsilon_0 r_c\Delta z_{dual}/\Delta r$ and
$\pi\epsilon_0(r_{+}^2-r_{-}^2)/\Delta z$ between neighbouring
voltages. The radii $r_{\pm}$ are dual-cell faces and the inner
face at the axis is zero. Sum the discrete charge on the metal
and check it against twice the stored energy at 1 V. The two sums
use the same field. The comparison checks implementation and signs.

The inferred extra height is $\delta h=(C_{10}-C_{160})/(dC_{160}/dh)$.
The frequency estimate uses $f\delta h/(h+\delta h)$. Neither
estimate feeds back into a Maxwell calculation.

## Reproduce

Run from a source checkout. The first command needs only the Python
standard library. The test and fresh solves need NumPy and SciPy.

```sh
python -B -S -m experiments.lab.grid.check
python -m unittest experiments.lab.grid.test_grid
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
out=$(mktemp -d)
python -m experiments.lab.grid.study "$out/fields.csv"
python -m experiments.lab.grid.static "$out/static.csv"
python -B -S -m experiments.lab.grid.check --folder "$out"
```

For an optional check of the grid settings, download the
[example project](https://optics.synopsys.com/hc/en-us/article_attachments/360056050894)
locally and run `python -B -S -m experiments.lab.grid.check --project path/to/monopole.fsp`.
The reader checks the file digest and reads the three coordinate records
and the PEC snap flag of that version. Only the derived results are
included here.
