"""Split resonance shifts and fixed-frequency admittances by field and location."""

import argparse
import csv
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import legvander

from .compute import CASES, FIXED, NU, ORDER, POINTS, STEPS, name, read
from .model import HEIGHTS, K_PER_MHZ, RADII, Model, active


def save(label, rows):
    path = Path(__file__).with_name(label + ".csv")
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def weights(t):
    """Clenshaw-Curtis weights on [0,1] for the supplied Lobatto nodes."""
    moments = np.zeros(len(t))
    moments[0] = 1.0
    return np.linalg.solve(legvander(2 * t - 1, len(t) - 1).T, moments)


def react(m, left, right):
    def inverse(x):
        return np.where(active(x.case), 1 / x.eps, 1.0)

    return (inverse(right) - inverse(left)) * m.product(m.gradients(left), m.gradients(right))


def crossing(m, left, right):
    """Two-root decomposition, with the small residual susceptance kept separate."""
    v = react(m, left, right)
    mass = left.q @ (m.mass @ right.q)
    factor = K_PER_MHZ * (left.k + right.k)
    shift = v.real / (factor * mass.real)
    moved = v.imag - factor * shift * mass.imag
    dG = shift * left.y.real / left.mhz - 2 * moved / left.drive.imag
    correction = (right.drive.imag * left.y.imag - left.drive.imag * right.y.imag) / (
        2 * factor * mass.real
    )
    return shift, dG, correction


def derivatives(m, x):
    local = m.local(x)
    df = -local.imag / x.dy.imag
    dG = local.real + x.dy.real * df
    return local, df, dG


def track(m, folder):
    states = [read(folder, name(i)) for i in range(ORDER + 1)]
    table, full, conductance = [], [], []
    w = weights(STEPS)
    for i, x in enumerate(states):
        local, df, dG = derivatives(m, x)
        full.append(NU * x.eps**2 * df)
        conductance.append(NU * x.eps**2 * dG)
        table.append(
            dict(
                t=STEPS[i],
                w=w[i],
                eps=x.eps,
                MHz=x.mhz,
                G_mS=1e3 * x.y.real,
                B_mS=1e3 * x.y.imag,
                dG_df=1e3 * x.dy.real,
                dB_df=1e3 * x.dy.imag,
                dG_de=1e3 * local.real.sum(),
                dB_de=1e3 * local.imag.sum(),
                df_de=df.sum(),
                dG_zero_de=1e3 * dG.sum(),
                residual=x.residual,
            )
        )
    save("tracking", table)
    light = np.einsum("i,ijlk->jlk", weights(STEPS[::2]), full[::2])
    total = np.einsum("i,ijlk->jlk", w, full)
    dG = np.einsum("i,ijlk->jlk", w, conductance)
    pair, gpair, _ = crossing(m, states[0], states[-1])
    flush = states[-1]
    u = m.gradients(flush)
    unsigned = (
        2 * m.product(u.conj(), u).real / (flush.drive.imag * flush.eps**2 * abs(flush.dy.imag))
    )
    rows = []
    for i, j, k in np.ndindex(total.shape):
        rows.append(
            dict(
                component=("Er", "Ez")[i],
                r1_mm=1e3 * RADII[j],
                r2_mm=1e3 * RADII[j + 1],
                z1_mm=1e3 * HEIGHTS[k],
                z2_mm=1e3 * HEIGHTS[k + 1],
                df_air=full[0][i, j, k] / NU,
                df_flush=full[-1][i, j, k] / (NU * flush.eps**2),
                bound_flush=unsigned[i, j, k],
                integral8_MHz=light[i, j, k],
                integral_MHz=total[i, j, k],
                pair_MHz=pair[i, j, k],
                integral_mS=1e3 * dG[i, j, k],
                pair_mS=1e3 * gpair[i, j, k],
            )
        )
    save("regions", rows)


def shifts(m, folder, level):
    tag = "fine_" if level == 2 else ""
    bare, flush = (read(folder, tag + key) for key in ("bare", "flush"))
    rows = []
    for case in CASES:
        if case == "bare" or (level == 2 and case in ("tips2", "eps20")):
            continue
        left = bare if case == "flush" else flush
        right = read(folder, tag + case)
        dF, dG, correction = crossing(m, left, right)
        _, df, _ = derivatives(m, left)
        epsilon = np.where(active(right.case), right.eps, 1.0)
        eps_change = epsilon - left.eps
        inv_change = 1 / epsilon - 1 / left.eps

        # Compare RMS radial E and D over exactly the changed region.
        # The two fields are at their respective resonance frequencies.
        def norms(x):
            u = m.gradients(x)
            density = m.product(u.conj(), u)[0].real / x.k**2
            changed = density * (eps_change != 0)
            electric = changed / np.where(active(x.case), x.eps, 1.0) ** 2
            return np.sqrt([electric.sum(), changed.sum()])

        Er, Dr = norms(right) / norms(left)
        rows.append(
            dict(
                case=case,
                level=level,
                unknowns=len(right.q),
                start_MHz=left.mhz,
                end_MHz=right.mhz,
                start_G_mS=1e3 * left.y.real,
                end_G_mS=1e3 * right.y.real,
                start_B_mS=1e3 * left.y.imag,
                end_B_mS=1e3 * right.y.imag,
                Er_MHz=dF[0].sum(),
                Ez_MHz=dF[1].sum(),
                residual_MHz=correction,
                Er_mS=1e3 * dG[0].sum(),
                Ez_mS=1e3 * dG[1].sum(),
                linear_MHz=(df * eps_change).sum(),
                inverse_MHz=-(df * left.eps**2 * inv_change).sum(),
                Er_ratio=Er,
                Dr_ratio=Dr,
                inner_MHz=dF[:, 0].sum(),
                tips4_MHz=dF[:, :, -3:].sum(),
                residual=max(left.residual, right.residual),
            )
        )
    return rows


def fixed(m, folder):
    rows = []
    for point in POINTS:
        base = read(folder, f"x{point}_flush")
        for key in FIXED:
            x = read(folder, f"x{point}_{key}")
            dy = -2 / base.drive * react(m, base, x)
            rows.append(
                dict(
                    x=point / 100,
                    case=key,
                    G_mS=1e3 * x.y.real,
                    B_mS=1e3 * x.y.imag,
                    Er_dG=1e3 * dy[0].real.sum(),
                    Ez_dG=1e3 * dy[1].real.sum(),
                    Er_dB=1e3 * dy[0].imag.sum(),
                    Ez_dB=1e3 * dy[1].imag.sum(),
                    residual=x.residual,
                )
            )
    save("shoulders", rows)


def perturb(m, folder):
    centre = read(folder, "flush")
    slopes = m.local(centre)
    rows = []
    for label in ("frequency", "uniform", "local_feed1", "local_film", "local_tips4"):
        high, low = (read(folder, label + sign) for sign in ("1", "-1"))
        if label == "frequency":
            direct = centre.dy
            step = 0.02
        else:
            mask = 1 if label == "uniform" else ~active(label[6:])
            direct = (slopes * mask).sum()
            step = 0.002
        fd = (high.y - low.y) / (2 * step)
        rows.append(
            dict(
                kind=label,
                step=step,
                dG=1e3 * direct.real,
                dB=1e3 * direct.imag,
                centred_G=1e3 * fd.real,
                centred_B=1e3 * fd.imag,
                residual=max(high.residual, low.residual),
            )
        )
    save("slopes", rows)


if __name__ == "__main__":
    jobs = dict(track=track, fixed=fixed, perturb=perturb)
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("tables", nargs="+", choices=(*jobs, "shifts"))
    args = parser.parse_args()
    mesh = Model(1)
    for label in args.tables:
        if label == "shifts":
            save("shifts", shifts(mesh, args.folder, 1) + shifts(Model(2), args.folder, 2))
        else:
            jobs[label](mesh, args.folder)
