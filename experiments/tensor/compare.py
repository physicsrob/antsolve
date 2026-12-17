"""Compare complete complex quantities; avoid phase/gain tests at field nulls."""

import csv
from time import perf_counter

import numpy as np

from ..reference.engine import normrel
from ..reference.models import RESULTS, ROOT, corpus
from .wire import ETA, K, Plan


def host(a):
    return a.detach().cpu().numpy() if hasattr(a, "detach") else np.asarray(a)


def eval_case(p, ref, order, tile=None):
    t = perf_counter()
    g = p.geometry()
    basis = p.basis(g)
    z, rhs, x, abc = p.solve(g, order=order, tile=tile)
    current = abc[0] + abc[2]
    v = p.voltage
    power = 0.5 * (v * current.conj()).real.sum()
    port = v[p.feeds] / current[p.feeds]
    nt, nphi = ref["gain"].shape
    th, ph = np.meshgrid(
        np.deg2rad(np.arange(nt) * 3), np.deg2rad(np.arange(nphi) * 6), indexing="ij"
    )
    field = []
    for i in range(0, th.size, 256):
        theta, phi = (p.alg.arr(a.ravel()[i : i + 256]) for a in (th, ph))
        field.append(np.array([host(y) for y in p.field(g, abc, theta, phi)]))
    et, ep = np.concatenate(field, axis=-1).reshape(2, nt, nphi)
    power = float(host(power))
    gain = 10 * np.log10(np.maximum(K * (abs(et) ** 2 + abs(ep) ** 2) / (ETA * power), 1e-120))
    z, rhs, x, current, port = map(host, (z, rhs, x, current, port))
    elapsed = perf_counter() - t
    mask = ref["gain"] > ref["gain"].max() - 60
    significant = abs(ref["matrix"]) > 1e-6 * abs(ref["matrix"]).max()
    mat_max = abs((z - ref["matrix"])[significant] / ref["matrix"][significant]).max()
    weights = np.zeros((3, p.n, p.n))
    for j, *abc in basis:
        for i, w in enumerate(abc):
            weights[i, host(j), np.arange(p.n)] += host(w)
    rows, cols, *data = ref["basis"].T
    target = np.zeros_like(weights)
    target[:, rows.astype(int) - 1, cols.astype(int) - 1] = data
    return dict(
        basis_rel=normrel(weights, target),
        matrix_rel=normrel(z, ref["matrix"]),
        matrix_max_rel=mat_max,
        rhs_rel=normrel(rhs, ref["rhs"]),
        coefficient_rel=normrel(x, ref["coeff"]),
        current_rel=normrel(current, ref["currents"]),
        port_rel=normrel(port, ref["impedance"]),
        port_abs_ohm=abs(port - ref["impedance"]).max(),
        power_rel=abs(power / ref["input_power"].sum() - 1),
        field_rel=normrel(np.stack((et, ep)), np.stack((ref["etheta"], ref["ephi"]))),
        gain_max_db=abs(gain[mask] - ref["gain"][mask]).max(),
        seconds=elapsed,
    )


def rows(large=False):
    for name, m in corpus():
        if m.ground == 2 or (m.n > 200) != large:
            continue
        folder = ROOT / ".build/snapshots" if large else RESULTS
        with np.load(folder / (name + ".npz")) as saved:
            ref = dict(saved)
        for device in (None, "cpu"):
            p = Plan(m, device)
            for order in (
                ("legacy", 2, 4, 6, 12, "moment") if not large else ("legacy", 6, "moment")
            ):
                row = eval_case(p, ref, order, 64 if large else None)
                print(
                    name,
                    device,
                    order,
                    "Z %.3g  I %.3g G %.3g"
                    % (row["port_rel"], row["current_rel"], row["gain_max_db"]),
                    flush=True,
                )
                yield dict(
                    name=name,
                    n=m.n,
                    backend="numpy" if device is None else "torch",
                    order=order,
                    **row,
                )


if __name__ == "__main__":
    import sys

    large = "--large" in sys.argv
    with open(RESULTS / ("large.csv" if large else "parity.csv"), "w") as f:
        for i, row in enumerate(rows(large)):
            if i == 0:
                w = csv.DictWriter(f, row.keys())
                w.writeheader()
            w.writerow(row)
            f.flush()
