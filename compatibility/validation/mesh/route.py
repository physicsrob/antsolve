"""Two design checks using today's wire kernel. See design.md."""

import torch

from antsolve import Model, Wire
from antsolve.kernels import Plan

from ..ladder import doublet


def routed(x, k, mhz):
    """Guide at (x, ±0.05, 11) m. At x = 3 each feeder runs 9 + 5 m."""
    wires = []
    for y, tip in ((-0.05, -10), (0.05, 10)):
        shack, guide, joint = (3, y, 2), (x, y, 11), (0, y, 15)
        wires.extend(
            (
                Wire(1, 9 * k, shack, guide, 0.001),
                Wire(2, 5 * k, guide, joint, 0.001),
                Wire(3, 10 * k, joint, (tip, y, 15), 0.001),
            )
        )
    wires.append(Wire(4, 1, (3, -0.05, 2), (3, 0.05, 2), 0.001))
    return Plan(Model(tuple(wires), ((4, 1, 1 + 0j),), mhz, ground=0, ge=0, soil=(13, 0.005)))


def resistance(x, k, mhz):
    """Independently reconstruct each perturbed design at the same counts."""
    plan = routed(x, k, mhz)
    a, _, c = plan.solve()[-1]
    return (1 / (a + c)[plan.feeds[0]]).real


def guide_check(k, mhz):
    plan = routed(3.0, k, mhz)
    dx = plan.starts.new_zeros((), requires_grad=True)

    def moved(points, leg):
        mask = points.new_tensor([w.tag == leg for w in plan.m.wires])
        return points + mask[:, None] * dx * points.new_tensor([1, 0, 0])

    # Each lower run ends at the guide where the corresponding upper run starts.
    g = plan.geometry(starts=moved(plan.starts, 2), ends=moved(plan.ends, 1))
    abc = plan.solve(g)[-1]
    current = (abc[0] + abc[2])[plan.feeds[0]]
    z = 1 / current
    accepted = current.real / 2
    if not torch.isfinite(z) or not torch.isfinite(accepted) or accepted <= 0:
        raise ArithmeticError("expected finite impedance and positive power for this control")
    (slope,) = torch.autograd.grad(z.real, dx)
    print(f"{mhz:g} MHz  k={k}  Z={z.item():.6f} ohm  dR/dx={slope.item():.6f} ohm/m")
    with torch.no_grad():
        deg = plan.profile.radians_per_degree
        theta = plan.starts.new_tensor(range(90, -1, -1)) * deg
        for azimuth in (60, 90):
            et, ep = plan.field(g, abc, theta, azimuth * deg)
            gain = plan.profile.two_pi * (et.abs() ** 2 + ep.abs() ** 2)
            peak, elevation = (gain / (plan.profile.eta * accepted)).max(0)
            print(
                f"  azimuth={azimuth} deg  peak={10 * peak.log10():.4f} dBi"
                f"  elevation={elevation.item()} deg"
            )
    for h in (0.0002, 0.0001):
        fd = (resistance(3 + h, k, mhz) - resistance(3 - h, k, mhz)) / (2 * h)
        print(
            f"  h={h:g} m  dR/dx={fd.item():.6f} ohm/m"
            f"  relative difference={abs(fd / slope - 1):.3g}"
        )


def midpoint_sum(offset):
    """A separate free-space control. Both wires point toward the antenna."""
    plan = Plan(doublet(10, 15, offset=offset))
    a, _, c = plan.solve()[-1]

    def midpoint(tag):
        (indices,) = (plan.tags == tag).nonzero()
        if len(indices) % 2 != 1:
            raise ValueError("expected a center at half the physical line length")
        return (a + c)[indices[len(indices) // 2]]

    return midpoint(3) + midpoint(4)


def main():
    for mhz in (7.1, 14.2, 28.4):
        for k in (1, 2, 4):
            guide_check(k, mhz)
    for x in (0, 3, -3):
        print(f"Free space  offset={x} m  midpoint sum={midpoint_sum(x).item():.8g} A")


if __name__ == "__main__":
    main()
