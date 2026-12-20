"""Print the reproducible reference tables for this experiment as Markdown."""

import numpy as np

from . import sphere, wire
from .checks import direct_self, point_budget, tube_budget


def table(header, rows):
    print()
    print("|", " | ".join(header), "|")
    print("|", " | ".join(["---"] + ["---:"] * (len(header) - 1)), "|")
    for row in rows:
        print("|", " | ".join(map(str, row)), "|")


def point_study():
    print("# Dielectric sphere benchmarks\n")
    print("See [the experiment](README.md) for units, geometry, methods and limitations.")
    print("\n## Point moments at twice the sphere radius\n")
    print("Values use 64 multipole degrees. Powers use 24 and a 1 A·m peak source.")
    values, controls = [], []
    for epsilon in (2., 4 - .2j):
        z, dd, de = sphere.self_slopes(10., .1, .2, epsilon)
        direct = direct_self(10., .1, .2, epsilon)
        for i, orientation in enumerate(["radial", "tangential"]):
            b = point_budget(epsilon, i)
            total = (376.73 * 100 / (6 * np.pi) + z[i].real) / 2
            label = f"{epsilon:g} {orientation}"
            values.append([label, f"{z[i]:.10f}", f"{dd[i]:.10f}", f"{de[i]:.10f}",
                           f"{b.radiation:.9f}", f"{abs(b.absorption):.9f}"])
            controls.append([label, *(f"{abs(v):.2e}" for v in (
                z[i] - direct[i], dd[i] + b.translation[2], de[i] - b.material,
                total - b.radiation - b.absorption, b.absorption - b.inward,
            ))])
    table(["εr and orientation", "ΔZ (Ω/m²)", "∂d (Ω/m³)", "∂εr (Ω/m²)",
           "Radiated (W)", "Absorbed (W)"], values)
    print("\nAbsolute discrepancies with unscaled interface and field calculations")
    table(["Case", "ΔZ (Ω/m²)", "∂d (Ω/m³)", "∂εr (Ω/m²)", "Power (W)",
           "Loss vs flux (W)"], controls)
    print("\n## Closing the air gap\n")
    print("Largest relative discrepancy across the two orientations against degree 4096, εr = 4−0.2j.")
    rows = []
    for ratio, orders in [(2., (8, 16, 32)), (1.25, (16, 32, 64)),
                          (1.02, (64, 128, 256, 512, 1024))]:
        def values(order):
            return np.array(sphere.self_slopes(10., .1, .1 * ratio, 4 - .2j, order=order))
        high = values(4096)
        for n in orders:
            err = abs((values(n) - high) / high).max(axis=1)
            rows.append([ratio, n, *(f"{v:.3g}" for v in err)])
    table(["d/a", "Degree", "ΔZ", "∂d", "∂εr"], rows)


def wire_study():
    print("\n## Loaded open tube\n")
    print("256 even and 256 odd currents, spectral cutoff 16384, 768 axial nodes, "
          "8 ring samples, 24 multipole degrees.")
    w = wire.bare(256, 16384)
    p = wire.project(256, 768, 8, 24)
    rows, powers = [], []
    for epsilon in (1., 2., 4 - .2j):
        feed = wire.solve(w, p, epsilon)
        b = tube_budget(epsilon, feed.current, p)
        rows.append([f"{epsilon:g}", f"{feed.shift:.9f}", f"{feed.frozen:.9f}",
                     f"{feed.derivative:.9f}", f"{b.translation[0]:.9f}"])
        accept = (feed.bare + feed.shift).real / 2
        powers.append([f"{epsilon:g}", f"{accept:.9f}", f"{b.radiation:.9f}", f"{abs(b.absorption):.9f}",
                       f"{abs(accept - b.radiation - b.absorption):.2e}",
                       f"{abs(b.absorption - b.inward):.2e}", f"{abs(feed.derivative - b.material):.2e}"])
    print(f"Bare input impedance {feed.bare:.9f} Ω. Extra digits are for reproducibility.")
    table(["εr", "ΔZ (Ω)", "Frozen current (Ω)", "∂εr (Ω)", "∂x center (Ω/m)"], rows)
    print("\nPower at 1 A peak feed current and absolute disagreements")
    table(["εr", "Accepted (W)", "Radiated (W)", "Absorbed (W)", "Power (W)",
           "Loss vs flux (W)", "∂εr (Ω)"], powers)

    print("\n### Refinements for εr = 4−0.2j\n")
    print("One change at a time from the case above. Basis counts are per parity.")
    rows = []
    lossy = 4 - .2j
    nominal = wire.solve(w, p, lossy)

    def perturb(label, matrix=w, features=p):
        f = wire.solve(matrix, features, lossy)
        rows.append([label, f"{f.shift:.9f}", f"{abs(f.shift - nominal.shift):.3g}",
                     f"{abs(f.derivative - nominal.derivative):.3g}"])

    for n in (16, 32, 64, 128):
        perturb(f"{n} modes", w[:2 * n, :2 * n])
    perturb("Cutoff 8192", matrix=wire.bare(256, 8192))
    perturb("576 axial nodes", features=wire.project(256, 576, 8, 24))
    perturb("4 ring samples", features=wire.project(256, 768, 4, 24))
    perturb("Centerline coupling", features=wire.project(256, 768, 1, 24))
    for order in (8, 16):
        perturb(f"Degree {order}", features=p[:order])
    table(["Change", "ΔZ (Ω)", "Absolute ΔZ change (Ω)", "Absolute ∂εr change (Ω)"], rows)

    print("\n### Check the sphere translation derivative\n")
    print("Re-solve at ±h along x, εr = 4−0.2j, 64 modes per parity, 192 axial nodes, "
          "4 ring samples, degree 20.")
    w = w[:128, :128]
    p = wire.project(64, 192, 4, 20)
    feed = wire.solve(w, p, lossy)
    derivative = tube_budget(lossy, feed.current, p).translation[0]
    print(f"Surface integral {derivative:.9f} Ω/m.")
    rows = []
    for h in (.001, .0005, .00025, .000125):
        samples = []
        for sign in (-1, 1):
            center = wire.CENTER + [h * sign, 0., 0.]
            features = wire.project(64, 192, 4, 20, center)
            samples.append(wire.solve(w, features, lossy).shift)
        diff = (samples[1] - samples[0]) / (2 * h)
        rows.append([f"{1e3 * h:g}", f"{diff:.9f}", f"{abs(diff / derivative - 1):.3g}"])
    table(["h (mm)", "Centered difference (Ω/m)", "Relative discrepancy"], rows)


def close_study():
    print("\n## A closer sphere exposes missing wire feedback\n")
    print("Move the sphere center to x = −45 mm only. The air gap becomes 10.478 mm. "
          "Use εr = 4−0.2j, 128 modes per parity, cutoff 16384, 384 axial nodes, "
          "8 ring samples, degree 48.")
    center = wire.CENTER + [.03, 0., 0.]
    eps = 4 - .2j
    w = wire.bare(128, 16384)
    p = wire.project(128, 384, 8, 48, center)
    feed = wire.solve(w, p, eps)
    budget = tube_budget(eps, feed.current, p, center)
    print(f"Material slope {feed.derivative:.8f} Ω. "
          f"Translation slope {budget.translation[0]:.7f} Ω/m.")
    print(f"Radiated {budget.radiation:.9f} W, absorbed {budget.absorption:.9f} W at 1 A peak. "
          f"Power residual {abs((feed.bare + feed.shift).real / 2 - budget.radiation - budget.absorption):.2g} W.")
    z, _ = wire.correction(p, eps, len(w))
    b = wire.ref.excitation(128)
    even = 1 / (b @ np.linalg.solve((w + z)[::2, ::2], b)) - feed.bare

    def row(label, shift):
        return [label, f"{shift:.9f}", f"{abs((shift - feed.shift) / feed.shift):.3g}"]

    table(["Model or refinement", "ΔZ (Ω)", "Relative change"], [
        row("Coupled", feed.shift),
        row("Linearized at εr = 1", (eps - 1) * wire.solve(w, p, 1.).derivative),
        row("Frozen wire current", feed.frozen),
        row("Even wire currents only", even),
        row("64 modes per parity", wire.solve(w[:128, :128], p, eps).shift),
        row("Degree 32", wire.solve(w, p[:32], eps).shift),
        row("288 axial nodes", wire.solve(w, wire.project(128, 288, 8, 48, center), eps).shift),
        row("4 ring samples", wire.solve(w, wire.project(128, 384, 4, 48, center), eps).shift),
    ])


if __name__ == "__main__":
    point_study()
    wire_study()
    close_study()
