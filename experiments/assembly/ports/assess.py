"""Compare complex quadratic power forms for one fixed assembly."""

import numpy as np

from .forms import extreme_error, hermitian, watts

FLOOR_W = 1e-13
HEAT_W = 1e-9


def pack(a):
    """Store complex numbers as [real, imag] pairs for ordinary JSON readers."""
    return np.stack((a.real, a.imag), axis=-1).tolist()


def unpack(a):
    values = np.asarray(a)
    return values[..., 0] + 1j * values[..., 1]


def assess(y, radiation, heat, radiation_low, heat_low):
    """Heat includes one matrix per absorbing body. All forms use siemens."""
    g = hermitian(y)
    values, basis = np.linalg.eigh(g)
    weak = basis[:, 0]
    q = sum(heat, start=np.zeros_like(g))
    r = hermitian(radiation)
    dropped = np.diag(np.diag(r))
    bad = g.copy()
    bad[0, 1] = bad[1, 0] = 2 * np.sqrt(abs(g[0, 0] * g[1, 1]))
    body_min = [float(np.linalg.eigvalsh(a)[0] / 2) for a in heat]
    heat_change = [a - b for a, b in zip(heat, heat_low, strict=True)]
    result = {
        "Y": pack(y),
        "R": pack(r),
        "heat": [pack(a) for a in heat],
        "R_low": pack(radiation_low),
        "heat_low": [pack(a) for a in heat_low],
        "weak_voltage": pack(weak),
        "weak_accepted_W": float(values[0] / 2),
        "weak_radiated_W": float(watts(r, weak)),
        "weak_heat_W": [float(watts(a, weak)) for a in heat],
        "min_radiated_W": float(np.linalg.eigvalsh(r)[0] / 2),
        "min_heat_W": body_min,
        "manufactured_min_W": float(np.linalg.eigvalsh(bad)[0] / 2),
        "reciprocity": float(np.linalg.norm(y - y.T) / np.linalg.norm(y)),
        "pass": False,
    }
    if values[0] <= 2 * FLOOR_W:
        return result
    result.update(
        balance=float(extreme_error(g, r + q - g)),
        incoherent=float(extreme_error(g, dropped + q - g)),
        radiation_change=float(extreme_error(g, r - radiation_low)),
        flux_change=[float(extreme_error(g, d)) for d in heat_change],
    )
    # q + floor <= 2 max(q, floor). This upper bound protects arbitrarily
    # weak mixtures without dividing by zero for a perfect conductor.
    result["heat_change_bound"] = [
        float(2 * extreme_error(a + 2 * HEAT_W * np.eye(len(a)), d))
        for a, d in zip(heat, heat_change, strict=True)
        if np.linalg.eigvalsh(a)[0] > -2 * FLOOR_W
    ]
    result["pass"] = (
        result["reciprocity"] < 1e-9
        and result["balance"] < 1e-3
        and result["incoherent"] > 1e-3
        and result["manufactured_min_W"] < -FLOOR_W
        and min([result["min_radiated_W"], *body_min]) >= -FLOOR_W
        and result["radiation_change"] < 5e-4
        and sum(result["flux_change"]) < 5e-4
        and max(result["heat_change_bound"], default=0) < 5e-3
    )
    return result


def mixture(report, solution, actual_heat):
    """Cross-check a separate solve, including radiation and per-body heating."""
    v = solution.voltage.detach().numpy()
    current = solution.current.detach().numpy()
    y = unpack(report["Y"])
    power = solution.accepted_power.item()
    radiation = solution.radiated_power(order=12).item()
    predicted = np.array([watts(unpack(body), v) for body in report["heat"]])
    heat = np.asarray(actual_heat)
    if heat.shape != predicted.shape:
        raise ValueError("expected one heat value per absorbing body")
    heat_error = abs(heat - predicted) / np.maximum(abs(predicted), HEAT_W)
    result = {
        "voltage": pack(v),
        "current_A": pack(current),
        "accepted_W": power,
        "radiated_W": radiation,
        "heat_W": heat.tolist(),
        "current_error": float(np.linalg.norm(y @ v - current) / np.linalg.norm(current)),
        "heat_error": heat_error.tolist(),
        "pass": False,
    }
    if power <= FLOOR_W:
        return result
    result.update(
        balance=float(abs(power - radiation - heat.sum()) / power),
        radiation_error=float(abs(watts(unpack(report["R"]), v) - radiation) / power),
        accepted_error=float(abs(watts(y, v) - power) / power),
    )
    result["pass"] = (
        result["current_error"] < 1e-9
        and result["accepted_error"] < 1e-9
        and result["balance"] < 1e-3
        and result["radiation_error"] < 1e-3
        and float(heat_error.max(initial=0)) < 0.01
    )
    return result
