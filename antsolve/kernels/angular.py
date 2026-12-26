"""Angular quadrature orders for power from a bounded set of sources."""

import math

_MAX_ORDER = 128


def power_order(kd: float) -> int:
    """Use the largest wave number times the source box diagonal, including images."""
    if not math.isfinite(kd) or kd < 0:
        raise ValueError("electrical size must be finite and nonnegative")
    # Power pairs sources by their separation, so the phase is exp(i*x*t)
    # with x <= kd and |t| <= 1. Reserve two degrees for transverse factors
    # in the n by 2n rule. The Bernstein ellipse of radius exp(0.7) then
    # gives a degree 2n-3 phase approximation error below 3e-5 at this
    # margin. Cancellation can still amplify relative power error.
    target = (1.09 * kd + 19) / 2
    if target > _MAX_ORDER:
        requested = math.ceil(target) if math.isfinite(target) else target
        raise ValueError(
            f"automatic power integration requires an order above {_MAX_ORDER} "
            f"(order {requested} for kd={kd:.6g}). "
            "Use explicit orders and check convergence independently."
        )
    return max(16, math.ceil(target))


def balance_orders(kd: float) -> tuple[int, int]:
    """Compare a deliberately coarser rule with a finer one to screen for aliasing."""
    n = power_order(kd)
    return n - 4, min(n + 8, _MAX_ORDER)


def soil_orders(minimum: float) -> tuple[int, int]:
    """Keep the 12/24 pair for small layouts and scale both grids with the screen."""
    if not math.isfinite(minimum) or minimum > _MAX_ORDER:
        raise ValueError(
            f"automatic power integration requires an order above {_MAX_ORDER} "
            f"(minimum {minimum:g}). Use explicit orders and check convergence independently."
        )
    high = max(24, math.ceil(minimum))
    return high // 2, high
