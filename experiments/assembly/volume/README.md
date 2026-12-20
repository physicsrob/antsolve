# How much does a second block change the dipole?

The [protocol](protocol.md) fixes the two placements, antenna, drive,
observations and comparison limits. The nominal calculation puts two
80 mm dielectric cubes in the 150 mm space between a dipole and a metal
plate. The gap between the blocks is 20 mm. A is closer to the dipole
tip and B is closer to the feed.

## A test for missing scattering paths

For the [nominal placement](nominal.csv), at the same 1 V peak drive,
adding B contributes $0.41745 + j1.02747$ Ω when A is present.
Adding B to the bare antenna contributes $0.39119 + j1.11778$ Ω.
The interaction is their difference, $0.02625 - j0.09031$ Ω.
Simply adding the separate predicted impedance changes would miss it.

One can retain all scattering via the conductors but suppress propagation
directly between A and B. Restoring those paths changes the complex
impedance by $-0.00187 - j0.11369$ Ω. This experiment answers a different
question from subtracting the separate solutions. The two blocks can
still change one another's incident fields through the currents they
induce on the metal.

| Nominal observation | Fine magnitude | Largest change on refinement |
| --- | ---: | ---: |
| Interaction | 0.094045 Ω | 0.000244 Ω |
| Direct-path control | 0.113704 Ω | 0.000255 Ω |
| Heat in A | 27.200 µW | 0.3243% |
| Heat in B | 1.964 µW | 0.4101% |

Both impedance signals exceed the largest refinement changes by more
than a factor of 380. The antenna accepts 1.88966 mW and radiates
1.86050 mW. Heat accounts for the remaining 29.164 µW.

## Reserved placement with a circular tube

With B at (−65, −15, 55) mm, the [volume calculation](reserved.csv)
predicts that the two blocks together add $2.02030+j4.98592$ Ω to the
bare impedance of $39.85369+j92.17045$ Ω. At 1 V peak the antenna
accepts 1.87058 mW, radiates 1.84114 mW and dissipates 26.972 µW in A
and 2.468 µW in B. Moving B alone toward the wire changes the impedance
at $0.00347+j0.03393$ Ω/mm. Moving both blocks together changes it at
$0.02493+j0.12007$ Ω/mm.

All 12 required observations pass the independent refinement checks.
The largest change with metal refinement is 0.0694% for the heat in A.
Voxel refinement moves the field slope for B by 0.3901% and its heat
by 0.2723%, the latter closest to its 0.5% limit. Sampling changes every
required observation by less than 0.016%. Power imbalance stays below
$5\times10^{-12}$ of accepted power.

These checks establish local numerical stability for the specified
separated geometry. Both the conductor model and B's position change
between placements, so their difference cannot isolate either effect.
The three impedance combinations involving B alone remain diagnostics
here. Commit `abec8d3` recorded the [digest](reserved.sha256) of the
first prediction and its controls before the surface results were
unsealed.

## Independent volume calculation

[The field solve](system.py) extends the [single-cube calculation](../../joint/reference/README.md).
Each cube has its own regular grid of electric field averages. A rigid
shift translates all the cells, including the material boundaries. On
the fine grid there are 82,944 complex field components in both cubes
together. No dielectric boundary currents or installed kernels enter the
reference.

Let $\chi$ be the block diagonal relative permittivity contrast and
$\alpha=jk\Delta V/\eta$. For conductor impedance matrix $Z$, real 1 V
drive $v$, cell fields $E$ and electric current moments $m$ in A m,
the equations are

$$
Zi=v+B^T m,\qquad E=B i+G\chi E,\qquad m=\alpha\chi E.
$$

$B$ maps conductor currents to cell-mean electric fields. Its ordinary
transpose returns the reaction to the conductor. $G$ contains the
[weak volume dyadic](../../physics/volume/vie.py) in each diagonal
block, including the distributional self field. The diagnostic solve
sets just the two off-diagonal blocks of $G$ to zero. Metal feedback
remains active through $B Z^{-1} B^T$.

### Translation without resampling the boundary

For [two disjoint cells](green.py), the dimensionless displacement $d$
from source to observer uses the cell side $h$ as unit length. Average

$$
\left[(kh)^2 I+\nabla_d\nabla_d^T\right]
\frac{\exp(-jkh|d|)}{4\pi |d|}
$$

over the difference of two uniform cell coordinates. Each axis has a
triangular weight $1-|u|$ on $[-1,1]$. There is a positive air gap, so
the kernel and its derivative are smooth. The convolution uses zero
padding. Reverse the displacement and transpose the dyad for the return
path. Moving B in $+x$ gives a factor $-1/h$ on the derivative of the
A-from-B table. A common translation leaves the whole table unchanged.

The [metal field samples](../../physics/joint/interpolate.py) stay fixed
in two 84 mm boxes. Differentiating the integral of the polynomial
interpolant gives the change in mean field over a translated cell.
The same linear system gives the tangent for either motion and for
each individual real permittivity. All four calculations check the
impedance tangent against the reciprocal reaction of the undifferentiated
solution. The two far-field motion derivatives include the phase change
of each moving emitter.

The [reciprocity tests](test_reciprocity.py) illuminate the whole
assembly with a plane wave from the observation direction. They compare
both received feed currents with the two transmitted polarizations.
The unconjugated product of receive and transmit fields inside one block
also recovers that block's material slope. These are compact controls on
both metals, with an offset chosen separately from the reserved case.

### Energy

For each cube $s$, use its internal field to obtain

$$
P_s=-\frac{\mathrm{Im}\,\alpha}{2}
\mathrm{Im}\,\chi_s\sum_{\ell\in s}|E_\ell|^2 .
$$

A [compact test](test_system.py) also computes the work from the metal
and the *other* block on that cube, then subtracts the scattering of
the cube itself. The global check integrates the squared magnitude of
the coherent far field over the sphere, including all cross terms, and
adds both heats before comparing with accepted power.

## What is independent?

* The nominal calculation uses the [earlier triangle metal](../../physics/plate/model.py).
  The metal equation, feed and some integration techniques are shared
  with the surface calculation. The one-body control recovers the earlier
  reference by making B transparent.
* The reserved calculation uses a [circular tube and rectangular plate](circular.py).
  It couples global axial and azimuthal modes on the open tube to all four
  parity sectors of the rooftop plate. Spatial integration of the metal
  field is checked against a separate Fourier far field. This changes
  the conductor basis and integration as well as the dielectric model.
* Both calculations use the same physical assumptions about the drive,
  ideal conductors and homogeneous materials. The last mesh changes
  measure local sensitivity. They cannot bound the remaining bias or
  establish accuracy for touching bodies.

## Mesh controls

The metal check changes only the metal. The voxel check changes the
grid from 24 to 16 cells per side in both cubes. The sampling check
changes Chebyshev order 10 to 9, metal field quadrature 8 to 7 and
the disjoint-cell quadrature 4 to 5. The self dyadic uses order 8.
The metal and cell operators are cached within a study and reused for
the four configurations and their derivatives.

| Placement | Fine metal | Metal control |
| --- | --- | --- |
| Nominal | 52 axial intervals, 12 sides, 20 × 20 plate | 52 intervals, 8 sides, 16 × 16 plate |
| Reserved | 96 axial modes, angular order 2, 24 × 24 plate | 64 modes, order 1, 20 × 20 plate |

For the nominal case each side count fixes a polygon inscribed in the
circular cross section. Its refinement also changes the metal geometry.
For the circular tube the angular basis retains both sine and cosine
terms. The two calculations use identical drive spans.

All 15 nominal observations move by less than half the respective
comparison limits. The largest percentage change is 0.728%
for the field slope of B on metal refinement. The heat in B comes
closest to its 0.5% refinement limit. The power imbalance stays below
$10^{-12}$ of accepted power. The previous one-block impedances and
field components are recovered to $5\times10^{-13}$ Ω and
$3\times10^{-15}$ V across all four meshes.

## Reproduction

The [replay](check.py) needs only the Python standard library.
Generation uses NumPy and SciPy, with a C++17 compiler and OpenMP for
the faceted metal. From the repository root, choose a fresh output path.

~~~sh
(cd experiments/assembly/volume && sha256sum -c reserved.sha256)
python -m experiments.assembly.volume.check reserved
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m unittest discover -s experiments/assembly/volume -t .
python -m experiments.assembly.volume.study nominal .build/volume/nominal.csv
python -m experiments.assembly.volume.check nominal --folder .build/volume
python -m experiments.assembly.volume.study reserved .build/volume/reserved.csv
python -m experiments.assembly.volume.check reserved --folder .build/volume
~~~

The CSV files use SI units. `air_`, `A_`, `B_` and `omit_` are
absolute observations. `dZ`, `dP` and `dQ` give the fully coupled solution
minus bare metal. P and Q are the two complex polarizations. `dx_`
moves both blocks in metres, `dx_B_` moves B alone and `deps_A_`, `deps_B_`
vary one real relative permittivity with fixed imaginary part. Each heat
is positive for a passive medium. The imbalance is total outgoing power
plus heat minus accepted work, divided by accepted work.
