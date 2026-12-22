# Will the clearance check miss an intersection?

The [surface validator](../../../antsolve/solvers/joint/mesh.py) projects
each pair of triangles onto candidate separating axes. One important
case is a pair on the same plane. Their face normals alone cannot tell
two overlapping panels from two separated ones. The validator therefore
tests in-plane axes as well.

We checked that calculation against [two sets of barycentric coordinates](check.py)
for a common point. The two answers agreed for all 8,192 random pairs.
When one vertex belongs to both triangles, this comparison asks whether
the triangles intersect **beyond** that vertex.

| Vertices in | Shared vertex | Intersections among 2,048 pairs |
| --- | --- | ---: |
| Plane | No | 1,313 |
| Plane | Yes | 1,239 |
| Space | No | 551 |
| Space | Yes | 355 |

The random cases do not probe floating-point limits. The
[unit tests](../../../tests/joint/test_mesh.py) separately cover touching,
containment, crossed strips, folded panels, invalid topology and mutable
input buffers. An accepted air gap still needs adequate integration
accuracy on the two facing surfaces.

~~~sh
python -m unittest tests.joint.test_mesh
python -m experiments.joint.mesh.check
~~~
