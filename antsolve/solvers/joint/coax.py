"""Lossless TEM line coupled to an exterior whip/case admittance."""

from dataclasses import dataclass

import torch


@dataclass(frozen=True)
class CoaxSolution:
    """Peak phasors and time-average powers in watts.

    The input plane is at the source. Input impedance excludes source
    series impedance, includes the bond and choke effects, and is infinite
    for an open input. Line voltage is inner
    relative to shield at that plane. Line input current is input_current.
    The mount line voltage and current are voltage[0] and current[0].
    """

    voltage: torch.Tensor
    current: torch.Tensor
    input_current: torch.Tensor
    input_impedance: torch.Tensor
    line_voltage: torch.Tensor
    line_matrix: torch.Tensor
    accepted_power: torch.Tensor
    source_series_power: torch.Tensor
    bond_power: torch.Tensor
    choke_power: torch.Tensor


def _scalar(value, name, device, *, real=False):
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a finite scalar")
    dtype = None if isinstance(value, torch.Tensor) else torch.complex128
    try:
        value = torch.as_tensor(value, dtype=dtype, device=device)
    except (TypeError, RuntimeError, OverflowError) as exc:
        raise ValueError(f"{name} must be a finite scalar") from exc
    if (value.ndim or value.dtype == torch.bool or value.layout != torch.strided
            or not torch.isfinite(value)):
        raise ValueError(f"{name} must be a finite scalar")
    if real and value.is_complex() and value.imag != 0:
        raise ValueError(f"{name} must be real")
    return value.real.to(torch.float64) if real else value.to(torch.complex128)


def _passive_impedance(value, name, device):
    value = _scalar(value, name, device)
    if value.real < 0:
        raise ValueError(f"{name} must have nonnegative real part")
    return value


def solve(y, *, zc, theta, vs=1.0, zs=0.0, bond_ohm=0.0, choke_ohm=None):
    """Terminate a lossless TEM line on a complex128 exterior admittance.

    V1 is whip relative to shield at the mount. V2 is case relative to
    shield at the source. All port currents enter the exterior model
    (I = y @ V). The ideal line joins the shield references internally.
    Its input current Is flows toward the mount. With
    exp(+jωt), the line matrix maps (V1, I1) to (U, Is), where U is the
    line input voltage. The peak Thevenin drive obeys Vs = U - V2 + Zs*Is.
    The source bond obeys V2 = -bond_ohm*(I2 + Is). A zero bond impedance
    shorts port 2, and None opens the bond so I2 = -Is.
    A 3x3 y requires a third exterior port across a straight shield
    section and a supplied choke_ohm, with V3 = -choke_ohm*I3.

    theta is electrical length in radians and zc is positive in ohms.
    Pass the returned voltage to the prepared exterior model's solve.
    """
    if (not isinstance(y, torch.Tensor) or y.shape not in ((2, 2), (3, 3))
            or y.dtype != torch.complex128 or y.layout != torch.strided):
        raise ValueError("y must be a dense 2x2 or 3x3 complex128 tensor")
    if not torch.isfinite(y).all():
        raise ValueError("y must be finite")
    zc = _scalar(zc, "zc", y.device, real=True)
    theta = _scalar(theta, "theta", y.device, real=True)
    vs = _scalar(vs, "vs", y.device)
    zs = _scalar(zs, "zs", y.device)
    if zc <= 0:
        raise ValueError("zc must be positive")
    if bond_ohm is not None:
        bond_ohm = _passive_impedance(bond_ohm, "bond_ohm", y.device)
    if (choke_ohm is None) != (y.shape == (2, 2)):
        raise ValueError("choke_ohm must be supplied exactly when y is 3x3")
    if choke_ohm is not None:
        choke_ohm = _passive_impedance(choke_ohm, "choke_ohm", y.device)

    c = theta.cos().to(y.dtype)
    js = 1j * theta.sin()
    line = torch.stack((c, zc * js, js / zc, c)).reshape(2, 2)
    basis = torch.eye(y.shape[0], dtype=y.dtype, device=y.device)
    u, source_current = line @ torch.stack((basis[0], y[0]))
    terminal_voltage = u - basis[1]
    bond_current = source_current + y[1]
    bond_row = bond_current if bond_ohm is None else basis[1] + bond_ohm * bond_current
    rows = [terminal_voltage + zs * source_current, bond_row]
    if choke_ohm is not None:
        rows.append(basis[2] + choke_ohm * y[2])
    system = torch.stack(rows)
    unit_voltage, info = torch.linalg.solve_ex(system, basis[0])
    if info != 0 or not torch.isfinite(unit_voltage).all():
        raise ValueError("coax circuit has no numerically finite unique solution")

    # Normalize to a unit drive so impedance also exists at zero excitation.
    unit_input = source_current @ unit_voltage
    is_open = unit_input == 0
    denominator = torch.where(is_open, 1, unit_input)
    unit_terminal_voltage = terminal_voltage @ unit_voltage
    impedance = torch.where(
        is_open, complex(float("inf"), 0), unit_terminal_voltage / denominator,
    )
    voltage = unit_voltage * vs
    current = y @ voltage
    input_current = unit_input * vs
    zero_power = input_current.real.new_zeros(())
    bond_power = zero_power if bond_ohm is None else (
        bond_ohm.real * (input_current + current[1]).abs().square() / 2
    )
    choke_power = zero_power if choke_ohm is None else (
        choke_ohm.real * current[2].abs().square() / 2
    )
    return CoaxSolution(
        voltage, current, input_current, impedance, u @ voltage, line,
        torch.vdot(current, voltage).real / 2,
        zs.real * input_current.abs().square() / 2,
        bond_power, choke_power,
    )
