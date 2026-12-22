"""Passive power tests using only the public deck and field interface."""

from math import cos, pi, radians, sin

import numpy as np

import antsolve
from experiments.solvers.validation.controls import write

F_MHZ = 287
# NEC-2 profile constants, in SI with frequency in MHz.
WAVELENGTH = 299.8 / F_MHZ
ETA = 376.73

BODIES = {
    "tilted": """GW 1 11 -.13 .12 .2 .19 .19 .55 .001
GE""",
    "skew": """GW 1 11 -.24 0 0 .24 0 0 .001
GW 2 9 .06 -.18 .10 .04 .19 .18 .0014
GE
LD 0 2 5 5 47""",
    "loop": """GW 1 7 0 0 0 .27 0 0 .001
GW 2 5 .27 0 0 .27 0 .18 .001
GW 3 7 .27 0 .18 0 0 .18 .001
GW 4 5 0 0 .18 0 0 0 .001
GE
LD 5 0 0 0 5.8e7""",
    "branch": """GW 1 6 0 0 0 .23 0 0 .001
GW 2 7 0 0 0 -.09 .24 0 .001
GW 3 6 0 0 0 -.07 -.08 .21 .001
GE
LD 2 3 0 0 180""",
}

WAVES = (
    antsolve.PlaneWave(1, 53, 21, 37, 0),
    antsolve.PlaneWave(2, 103, 42, 57, 0.49),
    antsolve.PlaneWave(3, 42, 114, 83, 0.78),
)


def program(body, w):
    return antsolve.parse_program(f"""CE
{BODIES[body]}
FR 0 1 0 0 {F_MHZ}
EX {w.kind} 1 1 0 {w.theta} {w.phi} {w.eta} 0 0 {w.axial_ratio}
RP 0 1 1 1000 {180 - w.theta} {180 + w.phi}
RP 0 17 32 1000 0 0 11.25 11.25
RP 0 33 64 1000 0 0 5.625 5.625
EN
""")


def extinction(wave, field):
    # EX points toward the source. In the propagation direction the
    # theta vector remains the same and the phi vector changes sign.
    angle = radians(wave.eta)
    c, s = cos(angle), sin(angle)
    q = (0j, -1j, 1j)[wave.kind - 1] * wave.axial_ratio
    polarization = np.array([c + q * s, -s + q * c])
    # exp(+jwt), peak electric field. The forward amplitude is r E.
    return -WAVELENGTH / ETA * np.vdot(polarization, field).imag


def scattered(obs, n):
    """Clenshaw-Curtis in cos(theta), periodic trapezoids in azimuth."""
    # Weights integrate T_k(u) exactly for k=0..n. Odd moments vanish.
    k = np.arange(n + 1)
    theta = k * pi / n
    chebyshev = np.cos(np.outer(k, theta))
    moments = np.zeros(n + 1)
    moments[::2] = 2.0 / (1 - k[::2] ** 2)
    weights = np.linalg.solve(chebyshev, moments)
    power = np.sum(abs(obs.values.reshape(2 * n, n + 1, 2)) ** 2, axis=2)
    return 2 * pi * (power.mean(0) @ weights) / (2 * ETA)


def measure(body, wave, solver, cuts):
    forward, coarse, fine = solver.execute(program(body, wave), subdivisions=cuts)
    first = forward.solution
    if first.accepted is not None or first is not coarse.solution or first is not fine.solution:
        raise AssertionError("expected one passive solution")
    removed = extinction(wave, forward.observations[0].values[0])
    low = scattered(coarse.observations[0], 16)
    high = scattered(fine.observations[0], 32)
    loss = first.loss + first.network_loss
    return dict(
        body=body,
        kind=wave.kind,
        solver=solver.name,
        cuts=cuts,
        extinction_w=removed,
        scattered_w=high,
        loss_w=loss,
        refinement=(high - low) / removed,
        imbalance=(high + loss) / removed - 1,
    )


def cases():
    for body in BODIES:
        for wave in WAVES:
            for solver, cuts in ((antsolve.DefaultSolver(), 1), (antsolve.DefaultSolver(), 2), (antsolve.NEC2(), 1)):
                yield measure(body, wave, solver, cuts)


if __name__ == "__main__":
    write(cases())
