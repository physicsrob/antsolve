"""Bounded screening of passive voltage drives over homogeneous soil."""

import warnings

import torch

from ..design._power import AirPower, integrated_power, minimum_order
from ..kernels import NEC2
from .accuracy import AccuracyWarning
from .problem import Response, far_field


def _upward(response, n):
    def project(theta, phi):
        t = torch.from_numpy(theta).repeat_interleave(len(phi))
        p = torch.from_numpy(phi).repeat(len(theta))
        fields = (
            far_field(response, a, b) for a, b in zip(t.split(128), p.split(128), strict=True)
        )
        return tuple(torch.cat(x).view(n, 2 * n) for x in zip(*fields, strict=True))

    return integrated_power(project, n, NEC2.eta, upper=True)


@torch.no_grad()
def check(response: Response, points_m, accepted_w: float, mhz: float, *, sommerfeld: bool) -> bool:
    """Warn on one detected failure. Reuse the solved currents outside AD."""
    loss = response.loss_w.detach()
    available = accepted_w - loss.item()
    if accepted_w <= 0:
        detail = f"nonpositive accepted power ({accepted_w:.5g} W) on a passive antenna"
    elif available <= 0:
        detail = f"no power left after wire losses ({available:.5g} W available)"
    else:
        # A coarse excess only triggers investigation. Never diagnose a
        # violation from a single grid or silently cap a required fine order.
        minimum = minimum_order(points_m, loss.new_tensor(NEC2.wavelength(mhz)))
        # Limit automatic checks to 96 x 192 directions. Larger layouts
        # need explicit air_power orders chosen for their electrical size.
        if minimum > 96:
            return False
        if hasattr(response, "detached_wire_fields"):
            response = response.detached_wire_fields()
        if _upward(response, 6) <= available:
            return False
        n = max(12, (int(minimum.item()) + 1) // 2)
        measure = AirPower(
            (n, 2 * n),
            loss.new_tensor(accepted_w),
            loss,
            _upward(response, n),
            _upward(response, 2 * n),
            minimum,
        )
        if not measure.exceeds_bound:
            return False
        detail = (
            f"upward radiation ({measure.upward_w.item():.5g} W) exceeds the available "
            f"power ({available:.5g} W) over passive soil"
        )
    advice = (
        "Check geometry, mesh and ground parameters."
        if sommerfeld
        else "For low wires compare with Sommerfeld ground (GN 2)."
    )
    warnings.warn(f"At {mhz:.9g} MHz, {detail}. {advice}", AccuracyWarning, stacklevel=4)
    return True
