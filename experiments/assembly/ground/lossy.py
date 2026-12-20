"""Check image extraction on the 15 mm square at 3 mm clearance."""

from argparse import ArgumentParser
import csv
from pathlib import Path

HERE = Path(__file__).parent


def angular(eps, order, tail, height, side):
    """Exact transform of a square split diagonally, full polar integration."""
    import numpy as np

    from ...physics.earth.wire import rays
    from .panels import K, ETA
    from .spectrum import _moments

    def component(a, b):
        # Integrate over y on each side of the diagonal, then over x.
        m0, m1 = _moments(a)
        n0, n1 = _moments(a + b)
        return side * (2 * n1 - n0 + m0 - (1 + np.exp(b)) * m1) / b

    span = np.sqrt(2) * K * side
    mu, u, weights, rs, rp = rays(order, eps, tail / (2 * K * height), step=0.65 * order / span)
    # Midpoints of a multiple of four keep both horizontal components nonzero.
    count = 4 * int(np.ceil(order + 0.5 * span * max(u)))
    phi = 2 * np.pi * (np.arange(count) + 0.5) / count
    c, s = np.cos(phi), np.sin(phi)
    result = np.empty_like(mu)
    for start in range(0, len(u), 32):
        sl = slice(start, start + 32)
        phase = 1j * K * side * u[sl, None]
        x, y = component(phase * c, phase * s), -component(phase * s, phase * c)
        te = np.mean(abs(-s * x + c * y) ** 2, axis=1)
        tm = np.mean(abs(c * x + s * y) ** 2, axis=1)
        result[sl] = rs[sl] * te - rp[sl] * mu[sl] ** 2 * tm
    z = ETA * K**2 / (4 * np.pi) * result * weights * np.exp(-2j * K * height * mu)
    return z.sum(), z @ (-2j * K * mu)


def rows():
    import numpy as np

    from .panels import MEDIA, PANELS, spatial

    mirrors = archive("clearance")
    adaptive = np.array(mirrors["3", "joint6"])
    panels = PANELS[:1].copy()
    panels[0, 0, 2] = 0.003
    for name in ("soil", "sea"):
        eps = MEDIA[name]
        gamma = (eps - 1) / (eps + 1)
        for n, tail in ((10, 22), (16, 32)):
            yield name, f"rays{n}", *angular(eps, n, tail, 0.003, panels[0, 1, 0])
        for n in (4, 6):
            point = spatial(eps, n, 14, 32, panels=panels)[:, 0, 0]
            image = spatial(None, n, 14, 32, panels=panels)[:, 0, 0]
            yield name, f"point{n}", *point
            yield name, f"split{n}", *(point + gamma * (adaptive - image))


def archive(name):
    with (HERE / (name + ".csv")).open() as stream:
        reader = csv.reader(stream)
        next(reader)
        return {(case, method): (complex(z), complex(slope)) for case, method, z, slope in reader}


def check():
    """Show the exploratory clearance sensitivity against the panel budgets."""

    def compare(data, case, method, ref):
        z, dz = (abs(a / b - 1) for a, b in zip(data[case, method], data[case, ref]))
        print(f"{case:>4} {method:>7} {z:.4g} {dz:.4g}")
        return max(z, dz)

    print("case  method  rel Z error  rel slope error")
    pec = archive("clearance")
    for height in ("12", "6", "3"):
        for name in ("point6", "weak6", "weak14", "joint6", "joint10"):
            error = compare(pec, height, name, "weak18")
            if name in ("weak14", "joint6", "joint10") and not error < 1e-4:
                raise ValueError((height, name))
    lossy = archive("lossy")
    for case in ("soil", "sea"):
        for name in ("rays10", "point4", "split4", "point6", "split6"):
            error = compare(lossy, case, name, "rays16")
            if name in ("rays10", "split4", "split6") and not error < 0.005:
                raise ValueError((case, name))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="refresh the lossy 3 mm CSV")
    args = parser.parse_args()
    if args.write:
        study = list(rows())
        with (HERE / "lossy.csv").open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["medium", "method", "reflected", "slope"])
            writer.writerows(study)
    check()
