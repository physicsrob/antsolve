"""Optional high-resolution continuation of the corner probe only."""

from .study import K, LOSSY, SIDE, components, relative
from .vie import Cube
from .wave import plane, probe


def corner(n):
    cube = Cube(n, SIDE, K)
    m, _ = cube.solve(plane(cube), LOSSY)
    point = (0.041, 0.039, 0.039)
    a, b = probe(cube, m, point, 3)
    e, h = probe(cube, m, point, 4)
    return n, *point, *components(e), relative(a, e), relative(b, h)


if __name__ == "__main__":
    print("n,x_m,y_m,z_m,Exr,Exi,Eyr,Eyi,Ezr,Ezi,E_quad_rel,H_quad_rel")
    for size in (40, 48):
        print(",".join(f"{x:.12g}" for x in corner(size)), flush=True)
