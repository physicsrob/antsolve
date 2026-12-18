# Geometry of the triangular sheets

[The generator](facets.py) constructs connected open sheets in free space at 299.792458 MHz. Each applied electric field is constant on a straight piece of continuous metal and integrates to 1 V peak along the axis. The sheet ends are open polygons with no caps.

| Shape | Centerline and radius | Driven interval | Axial intervals at level 1 |
| --- | --- | --- | ---: |
| [Straight dipole](../../benchmarks/models/half.nec) | 0.5 m along z, 1 mm radius | 0.5/21 m centered at zero, toward +z | 26 |
| [Rounded bend](protocol.md#controls-and-physical-problems) | Two 0.25 m reaches, tangent 10 mm quarter circle, 1 mm wire radius | z from −50 to −25 mm, toward +z | 28 |
| [60° fan](../../benchmarks/models/fan_60.nec) | Two three-way joints on the original axes, radius 0.5 mm | x from −5 to +5 mm, toward +x | 42 |

The fan retains all four tip positions, the two joints at x = ±10 mm and the full 20 mm bridge. We shortened the **driven** part of that bridge to 10 mm so its edges stay clear of the joints. This changes the original excitation.

## How the branches meet

At a joint, take an outgoing unit vector $t$ and a point $\rho$ on its transverse polygon measured from the node. For every other outgoing unit vector $v$, require that the point $\rho + s t$ projects at least as far on $t$ as on $v$. The shared seam starts at

$$
s = \max_v \frac{\rho\cdot v}{1-t\cdot v}.
$$

On each half of the rim this becomes $a |\cos\phi|\cot(\beta/2)$ for the adjacent angle $\beta$ of 60°, 120° or 180°. Here $a$ is the wire radius and $\phi$ starts in the xz plane. An integer multiple of four sides places vertices at both shared poles $y=\pm a$. The two half-rims of each branch join their neighbors edge for edge. There are no interior partitions or junction caps. Coincident vertices use a common index, keeping the original coordinates. This is a specified sharp union of equal sections. A solder fillet would be a different geometry.

## What refinement changes

* Each axial count multiplies by `level`. Long spans approaching open ends have cuts at fractions $\sin^2(\pi i/(2N))$. The fan adds a transition from each trimmed arm to a perpendicular ring 1.5 mm from its node. The bend has $4$ times `level` equal angular intervals on the exact centerline arc. The intervening sheet follows chords.
* The transverse polygons inscribe a circle of fixed radius. With $n$ sides their perimeter is $n\sin(\pi/n)/\pi$ of the circumference, a shortfall of 2.55% at eight sides and 0.64% at sixteen. Increasing `around` changes both the surface shape and the current discretization.
* `checker=True` alternates diagonals by axial band and azimuth, changing half the diagonals on the same flat quadrilaterals. Alone, `flip=True` reverses every diagonal and mirrors these planar sweeps across y = 0. That provides a symmetry check. The checkerboard gives a separate check on diagonal sensitivity.

Run `python -m unittest experiments.bends.test_facets` with NumPy from the checkout root. [The tests](test_facets.py) check winding, edge incidence, open rims, Euler characteristic, all three types of welded seam, the driven area and fields, and the diagonal change.
