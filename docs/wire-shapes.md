# Arcs, tapers and helices

A wire declaration keeps its original tag and segment numbering from the input deck. The backend expands curved wires and tapers to straight segments before applying transformations, scaling and GE connections. This lets the standard wire kernels, junction rules, loads, feed selection and plot output operate on the same geometry. The structure specification still shows each raw declaration once. Check the segmentation table for the final dimensions in metres.

## Supported inputs

| Input | Geometry |
| --- | --- |
| `GA tag n radius start end wire_radius` | An arc of `n` chords in the XZ plane. Angles are in degrees from +X toward +Z. Both increasing and decreasing angles work. A full circle joins through the ordinary GE connection rule. |
| `GW tag n x1 y1 z1 x2 y2 z2 0` then `GC 0 0 ratio r1 r2` | A straight wire with a geometric progression of segment lengths and another progression of segment radii. A blank GW radius also requests a taper. The final segment ends at the stated endpoint. |
| `GH tag n spacing length a1 b1 a2 b2 wire_radius` | A helix or tapered spiral in the NEC2DX free-field profile. The start and end semiaxes are `a1,b1` and `a2,b2`. The axial coordinate always increases. A negative length swaps X and Y. The 1981 fixed-column profile has no GH. |

Both historical programs use only the first four real fields on `GA`. A fifth value included by some editors has no effect. On `GC` only the first three real fields matter. The [paired replay](../tests/test_wire_shapes_reference.py) checks this with a tapered wire connected to an arc.

GA accepts a nonzero span below 360.00001°. A full loop requires three or more segments. GC must follow the zero-radius GW immediately, with at least two segments and positive ratio and radii. A ratio within 10⁻⁶ of unity selects uniform lengths. For GH, supply nonzero spacing and length, positive X semiaxes and wire radius, and nonnegative Y semiaxes. In the cylindrical branch (`a1 = a2`) a zero `b1` defaults to `a1` and `b2` is unused. In the tapered branch a zero `b2` defaults to `a2`, while `b1` stays as given. The implementation checks the 4,096-segment limit before expanding a declaration.

The [wire expansion routines](../antsolve/wire_shapes.py) follow the historical ARC, WIRE and HELIX routines. In the [NEC2DX source](../compatibility/fortran/README.md), see lines 1056–1100, 2516–2556, 4809–4884 and 8856–8916. HELIX uses `3.1415926` for π, distinct from the general angular constants. The elliptical pitch and turn length use the original expression. A tapered helix reports the cone angle in radians.

## Validation

The [bounded controls](../tests/test_wire_shapes_reference.py) cover reversed arcs, closed loops, a grounded arch, reflection, rotation, translation, scaling, joined wires, independent radius and length changes, EK, both helix orientations, elliptical sections and changing semiaxes. Each deck has at most 40 segments, one drive and eight observation directions. The runner pins all input bytes and both executables and checks field boundaries before invoking either build. It accepts no external deck paths.

| Historical build | Successful comparisons | Printed fields compared | Different fields |
| --- | ---: | ---: | ---: |
| January 1981, fixed columns | 17 / 17 | 7,592 | 0 |
| NEC2DX, free fields | 26 / 26 | 13,018 | 0 |

These are small development controls. The [existing NEC2DX probes](../compatibility/contracts/probes.tsv) for `arc`, `loop`, `taper` and `helix` also pass the complete [listing comparison](../compatibility/acceptance/criteria.md). The results measure compatibility with those programs. They do not establish the physical accuracy of tapered or curved wire approximations.

Run the offline tests with the optional archived study for those four probes.

```sh
ANTSOLVE_STUDY=.build/recovered-run python -m unittest tests.test_wire_shapes tests.test_wire_shapes_reference
```

Reproduce the 41 native comparisons in a fresh directory with both pinned builds.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -m tests.test_wire_shapes_reference --printed .build/printed --build .build/reference \
  --output .build/wire-shape-runs > .build/wire-shapes.tsv
```
