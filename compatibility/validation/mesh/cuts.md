# Moving a power balance boundary by 10 mm

**The best single split by global power balance makes the straight dipole's
local balance slightly worse at 30 mm and much better at 40 mm.** These
distances are half sides of cubes centered on the 1 V source. The smaller
cube is the [registered region](protocol.md). After reviewing the
[single splits](evidence/comparisons.csv), we chose the best by global
balance, group 9, and the pair next to the drive, group 10. Both splits
leave the driven span intact.

[Measured real powers](evidence/cuts.csv) in µW at order 16 with tighter field quadrature

| Dipole | Far − input | 30 mm box − input | 40 mm box − input | Flux on both strips |
|---|---:|---:|---:|---:|
| Original | −3.565 | +92.894 | +4.633 | −88.261 |
| Split group 9 | −0.240 | +93.025 | −0.257 | −93.282 |
| Split group 10 | −247.469 | −246.564 | −241.440 | +5.124 |

Group 9 begins at |z| = 35.714 mm, between the cuts. Its small global
discrepancy coexists with a 93 µW surplus inside the smaller box and an
almost equal deficit across the two 10 mm strips of wire surface. Group 10
retains a large deficit at both cuts. A box measures the whole enclosed
region. Check how the result changes with its boundary before attributing a
discrepancy to the source.

## Accounting for the change

Let F(w) be the outward flux of ½ Re(E × H*) through a cube of half side w,
excluding the two 1 mm radius metal cross sections. Integrate the same
quantity outward **from the wire into air** on both cylindrical strips
30 mm < |z| < 40 mm to get T. Neither strip touches the drive. On the
boundary of the air between cubes the inner cube and strip normals reverse.
The [real power theorem](laws.md#power-leaving-the-antenna) in this lossless
air gives

    F(40 mm) − F(30 mm) − T = 0.

This is the CSV's closure check. A perfect conductor would also give T = 0.
The thin-wire fields can satisfy the air balance while violating the
conductor condition. Negative T means net flux toward the nominal conductor.

[The calculation](cuts.py) splits each strip at the segment boundary and
uses Gauss–Legendre integration in z. Rotational symmetry gives the ring
integral from one azimuth and the circumference. The boxes use the original
[pierced faces](regions.py). Each mesh is solved once. Only the near-field
projection changes between the ordinary Romberg tolerance of 10⁻⁴ and the
[tighter control](thin-wire.md#how-we-checked-the-field-evaluation) of 10⁻⁸.

At the ordinary tolerance, group 9's 40 mm residual changes from +12.565
to −0.188 µW as the surface order rises from 8 to 16. Closure misses by
12.891 and 0.078 µW. With tighter projection the same currents give −0.259
and −0.257 µW. All three tighter order-16 closure errors are below 0.15 pW.
This checks numerical integration of the same fields. Current accuracy
remains an open question.

Run from the repository root with CPU PyTorch and NumPy.

~~~sh
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m compatibility.validation.mesh.cuts > /tmp/cuts.csv
python -m unittest tests.test_mesh_cuts
~~~
