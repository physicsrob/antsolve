# Plane-wave excitation

[ETMNS in PyTorch](../antsolve/kernels/incident.py) builds the complex right-hand side for one incident wave on a wire, patch or mixed model. It follows the plane-wave branch in the [January 1981 listing](../compatibility/printed/README.md) and [NEC2DX](../compatibility/fortran/README.md). Both builds use the same field signs, angle conversion and incident admittance.

```python
from antsolve.kernels.incident import PlaneWave, plane_rhs

wave = PlaneWave(kind=2, theta=32, phi=70, eta=17, axial_ratio=0.45)
rhs = plane_rhs(wave, geometry, surface, ground=0, soil=(13, 0.005))
```

The three angles in degrees come from EX F1–F3. EX F6 is the axial ratio. The caller supplies one direction per call and handles the angular increments in F4 and F5. Geometry centers use wavelengths. A surface-only solve supplies empty wire arrays and a wire-only solve passes `surface=None`. The result has N + 2M complex128 entries for N segments and M patches.

## Fields and test directions

Let **w** point along propagation, opposite the radial unit vector at (θ, φ). Let **p** = cos(η) **e**θ + sin(η) **e**φ and **q** = **w** × **p**. The incident electric polarization is **p** + a **q**. The magnetic polarization is **q** − a **p**.

| EX kind | Polarization | a |
| --- | --- | --- |
| 1 | Linear | 0, independent of F6 |
| 2 | Right-handed | −j F6 |
| 3 | Left-handed | +j F6 |

Each center **r** receives the factor exp(−j 6.283185308 **w** · **r**). A wire equation uses the negative electric field along the wire. A patch equation uses the magnetic field in the signed T2 then T1 directions. The [mixed matrix](../antsolve/kernels/mixed.py) stores the opposite of those directions in `surface.tests`. ETMNS scales the magnetic polarization by its independent admittance 2.654420938 × 10⁻³ S. No patch area factor enters the excitation.

For perfect ground both reflection coefficients are −1. Ordinary finite ground and Sommerfeld ground use identical incident-wave reflection coefficients. The reflected wave reverses its vertical propagation component. The reflected magnetic polarization interchanges the horizontal and vertical coefficients and reverses the image sign relative to the electric polarization. A [Sommerfeld table](somnec.md) affects the interaction matrix separately.

## Validation

The [offline tests](../tests/test_incident_kernel.py) cover the phase origin, handedness, reversed normals, the perfect image and geometry gradients. They also solve a two-dipole and cube model using the PyTorch matrix and compare selected complex drive and current entries to unrounded native values.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
.venv/bin/python -m unittest tests.test_incident_kernel
```

The [native comparison](../tests/test_incident_kernel_trace.py) uses the two pinned builds and a [recovered study](../compatibility/reproduce.md) under `.build`. It adds diagnostic writes to temporary source copies and verifies the original listings after removing timing lines. The test reads normalized geometry at ETMNS, the unfactored native matrix, the right-hand side, solved coefficients, wire basis terms and Cartesian currents. It checks the computed drive directly and solves the native matrix with that drive in PyTorch. Using the captured matrix and wire basis isolates the excitation from operator assembly, input scheduling and reported scattering quantities.

```sh
ANTSOLVE_NATIVE=.build .venv/bin/python -m unittest tests.test_incident_kernel_trace
.venv/bin/python -m tests.test_incident_kernel_trace .build > .build/incident.tsv
```

Each profile covers six incidences from manual examples 7 and 8, five from Delaware patch examples 1–3, and twelve from the [mixed cube controls](mixed-controls.md). The latter exercise EX 1–3 at (32°, 70°, 17°) with F6 = 0.45 over free space, perfect ground, finite soil and Sommerfeld ground. Each profile compares 620 complex drive entries, 286 wire currents in A and 167 Cartesian patch current vectors in A/m.

| Largest relative 2-norm difference in one incidence | Both profiles |
| --- | ---: |
| Wire equations | 1.61 × 10⁻¹⁶ |
| Surface equations | 2.51 × 10⁻¹⁶ |
| Expansion coefficients | 6.52 × 10⁻¹⁵ |
| Wire center currents | 6.58 × 10⁻¹⁵ |
| Cartesian surface currents | 3.88 × 10⁻¹⁵ |

The largest relative residual of the recorded native system was 1.23 × 10⁻¹⁴. The test flags a relative discrepancy or residual at or above 10⁻¹⁰. Missing wire or patch blocks produce blank entries in the TSV. These measurements describe the historical numerical convention on these examples.
