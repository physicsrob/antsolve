"""Read the 1962 case II model by current and by the transverse field in air."""

import argparse
import csv

import numpy as np

from experiments.lab.bench import model
from antsolve import DefaultSolver
from antsolve.solvers.joint.feeder import fit_current_waves, pair_currents


def voltage(state, z, order):
    """Right minus left potential along a straight path between the nearest surfaces."""
    u, w = np.polynomial.legendre.leggauss(order)
    half = model.SPACING / 2 - model.RADIUS
    x, heights = np.meshgrid(half * u, z)
    points = np.column_stack((x.ravel(), np.zeros(x.size), heights.ravel()))
    e, _ = state.near_field(points)
    return -half * (e[:, 0].numpy().reshape(x.shape) @ w)


def solve(phase, trial):
    setting = model.TRIALS[trial]
    feed = model.port(phase, setting)
    state = DefaultSolver().solve_surfaces(feed, frequency_hz=model.FREQUENCY, order=setting.order)
    z = -np.linspace(0.090, 0.360, 61)
    pair = pair_currents(state, (0, 10), (0, 4), z, direction=(0, 0, 1))
    fit = fit_current_waves(z, pair.differential, beta=state.k, plane_m=0.0)
    current = fit.reflection.item()
    common = (pair.common.norm() / pair.differential.norm()).item()
    # Read the voltage at every fifth station, including both ends of
    # the original window. No line impedance enters the voltage fit.
    x = z[::5]
    subset = fit_current_waves(x, pair.differential[::5], beta=state.k, plane_m=0.0)
    phase_factor = np.exp(1j * x * state.k)
    m = np.column_stack((phase_factor.conj(), phase_factor))
    waves = []
    for order in (8, 16):
        v = voltage(state, x, order)
        (a, b), _, _, _ = np.linalg.lstsq(m, v, rcond=None)
        waves.append(b / a)
    # Resolve V and I jointly as a third check with the published Yc.
    zi = pair.differential.numpy()[::5] * (1000 / model.YC_MS)
    joint = (phase_factor.conj() @ (v - zi)) / (phase_factor @ (v + zi))
    return dict(
        trial=trial,
        beta_h=phase,
        current_real=current.real,
        current_imag=current.imag,
        field_real=waves[-1].real,
        field_imag=waves[-1].imag,
        joint_real=joint.real,
        joint_imag=joint.imag,
        current_residual=fit.relative_residual.item(),
        common_ratio=common,
        sampling_change=abs(subset.reflection.item() - current),
        field_residual=np.linalg.norm(v - m @ [a, b]) / np.linalg.norm(v),
        quadrature_change=abs(waves[-1] - waves[0]),
        forward_ohm_real=(a / subset.incident.item()).real,
        forward_ohm_imag=(a / subset.incident.item()).imag,
    )


def sweep(target):
    writer = None
    for phase in model.STATIONS:
        for trial in ("nominal", "axial", "angular") if phase == 1 else ("nominal",):
            row = solve(phase, trial)
            if writer is None:
                writer = csv.DictWriter(target, list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            target.flush()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("target")
    args = parser.parse_args()
    with open(args.target, "x", newline="") as target:
        sweep(target)
